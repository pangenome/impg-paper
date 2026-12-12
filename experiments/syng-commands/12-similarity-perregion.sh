#!/usr/bin/env bash
# similarity --gfa-engine poa -d 100 one region at a time, SYNG and PAF: wall time, peak memory, intervals and bp fed to the POA,
# longest interval. LEU2 on SYNG is skipped unless ALL=1 (372 GB in the 20-region run).
# Usage: 12-similarity-perregion.sh <build name>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/prof/sim-$1; mkdir -p $O
BED=$B/ci-tmp/refine-syng/out/regions.bed
printf "region\tname\tinput\tintervals\tbp\tlongest\twall_s\tmax_rss_kB\n" > $O/perregion.tsv
while read -r c s e n; do
  for x in "syng -a $SYNG --syng-max-chain-gap $GAP" "paf -a $PAF -i $PAF.impg"; do
    set -- $x; m=$1; shift
    [ "$m$n" = syngLEU2 ] && [ "${ALL:-0}" != 1 ] && continue
    $U query "$@" --sequence-files $SFA --subset-sequence-list $CER -r $c:$s-$e -d 100 -o bed -t $THREADS > $O/$n.$m.bed 2> /dev/null
    taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$n.$m.time $U similarity "$@" --sequence-files $SFA --subset-sequence-list $CER \
      -r $c:$s-$e --gfa-engine poa -d 100 -t $THREADS > $O/$n.$m.tsv 2> $O/$n.$m.log
    printf "%s:%s-%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $c $s $e $n $m $(wc -l < $O/$n.$m.bed) $(awk '{s+=$3-$2} END{print s}' $O/$n.$m.bed) \
      $(awk '{print $3-$2}' $O/$n.$m.bed | sort -n | tail -1) $(cat $O/$n.$m.time) >> $O/perregion.tsv
    log "$(tail -n 1 $O/perregion.tsv)"
  done
done < $BED
log end
