#!/usr/bin/env bash
# One setting on the 333 regions, chromosome by chromosome: impg query -o bed (projected intervals) and impg refine
# --max-extension 0 --support-output (haplotypes spanning 1 kb at both region edges), as syng-missing-pairs/02-run.sh,
# -d 10k, --syng-max-chain-gap 30000 for SYNG. LABEL paf = the truth: the same commands on COSIGT's minimap2 PAF.
# Usage: 02-run.sh LABEL BASE|FIX THREADS [impg options...]   (writes $W/runs/LABEL/{q.bed,r0.sup,time.tsv} and LABEL.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
lab=$1; bin=${!2}; t=$3; shift 3
O=$W/runs/$lab; rm -f $O.done; rm -rf $O; mkdir -p $O/chr
log "start $lab: $bin ($(git -C $(dirname $bin)/../.. rev-parse --short HEAD)), options '$*', threads $t, cores $CORES"
for bed in $W/regions/bed.*.bed; do
  C=$(basename $bed .bed); C=${C#bed.}
  if [ $lab = paf ]; then IN="-a $PAF/$C/$C.paf.gz -i $GH/impg-index/$C.impg"; else IN="-a $IDXS/$C/panel --syng-max-chain-gap 30000 $*"; fi
  IN="$IN --sequence-files $PART/$C.fa.gz $GREF/$C.grch38.fa.gz -b $bed -d 10k -t $t -v 1"
  for s in query refine0; do
    [ $s = query ] && cmd="query $IN -o bed" || cmd="refine $IN --max-extension 0 --pansn-mode haplotype --support-output $O/chr/$C.r0.sup"
    /usr/bin/time -f "$C\t$s\t%e\t%U\t%M" -a -o $O/time.tsv taskset -c $CORES $bin $cmd > $O/chr/$C.$s.out 2> $O/chr/$C.$s.err
  done
  awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/chr/$C.refine0.out   # refine off keeps every region
  log "$lab $C: $(wc -l < $bed) regions, q.bed $(wc -l < $O/chr/$C.query.out) rows, r0 support $(wc -l < $O/chr/$C.r0.sup), $(grep -P "^$C\t" $O/time.tsv | tr '\n' ' ')"
done
cat $O/chr/*.query.out > $O/q.bed; cat $O/chr/*.r0.sup > $O/r0.sup
log "end $lab: q.bed $(wc -l < $O/q.bed) rows, r0 support $(wc -l < $O/r0.sup), wall/user s $(awk '{w += $3; u += $4} END {print w, u}' $O/time.tsv)"
echo 0 > $O.done
