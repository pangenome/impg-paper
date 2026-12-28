#!/usr/bin/env bash
# Part A on lambda01, impg $C. The regions, the truth and the commands are those of experiments/syng-vs-paf-settings/04-run.sh.
# index: the impg index of each set of FastGA alignments (PAFS in config.sh), the SYNG index of the 48 haplotypes, and the single alignments of each set in the regions before impg joins them (query --no-merge, $W/pieces/SET.bedpe).
# run: impg query -o bed and impg refine --max-extension 0 (the haplotypes that span the region as given) on the 7,191 regions.
# Usage: 02-yeast.sh index THREADS | 02-yeast.sh run SET.dDISTANCE THREADS   (SET: a name of PAFS or syng.gGAP, where GAP is --syng-max-chain-gap. Writes $W/runs/NAME/ and NAME.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
tm() { local n=$1; shift; /usr/bin/time -f '%e\t%U\t%M' -o $O/$n.time taskset -c $CORES nice -n 10 "$@"; }   # wall s, user s, peak KiB
if [ $1 = index ]; then
  O=$W/index; mkdir -p $O $W/pieces; echo running > $O.done; trap 'echo $? > $O.done' EXIT
  for s in ${!PAFS[@]}; do
    tm $s $IMPG index -a ${PAFS[$s]} -i $O/$s.impg -f -t $2 -v 1 2> $O/$s.err
    tm $s.pieces $IMPG query -a ${PAFS[$s]} -i $O/$s.impg -b $S/regions/regions.bed --no-merge -o bedpe -t $2 -v 1 > $W/pieces/$s.bedpe 2> $O/$s.pieces.err
  done; tm syng $IMPG syng -f $FA -o $SYNG -t $2 -v 1 2> $O/syng.err
  log "indexes: $(ls -l $O | awk 'NR > 1 {print $5, $NF}' | paste -sd' ')"; exit
fi
n=$2; t=$3; s=${n%.d*}; d=${n##*.d}; O=$W/runs/$n; mkdir -p $O; echo running > $O.done; trap 'echo $? > $O.done' EXIT
case $s in syng.g*) IN="-a $SYNG --sequence-files $FA --syng-max-chain-gap ${s#syng.g}";; *) IN="-a ${PAFS[$s]} -i $W/index/$s.impg";; esac
B=$S/regions/regions.bed; log "start $n: $IMPG ($(git -C $SRC rev-parse HEAD)), $IN -d $d, threads $t, regions $(wc -l < $B)"
tm query $IMPG query $IN -b $B -d $d -o bed -t $t -v 1 > $O/q.bed 2> $O/q.err
tm refine $IMPG refine $IN -b $B -d $d --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t $t -v 1 > $O/r0.tsv 2> $O/r0.err
awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/r0.tsv   # refine keeps every region as given
log "end $n: q.bed $(wc -l < $O/q.bed) rows, r0.sup $(wc -l < $O/r0.sup). Wall s, user s, KiB: query $(cat $O/query.time), refine $(cat $O/refine.time)"
