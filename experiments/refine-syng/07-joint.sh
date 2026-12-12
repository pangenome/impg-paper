#!/usr/bin/env bash
# Refine edge search: impg main $MERGED (seq: left edge alone, then right edge alone, then left again)
# vs main + feat/refine-joint-flanks (joint: every (left, right) pair of the step grid), on the 20 regions of out/regions.bed.
# For each build: refine on SYNG, paf.cer and paf.all (-d 10k, --pansn-mode haplotype), 3 repeats each:
# the repeats must give byte-identical outputs (the joint search skips pairs in parallel), the time is the median of 3.
# Then compare.py joins seq and joint per input.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$W/out/joint; mkdir -p $O
BED=$W/out/regions.bed
TSV=$O/runs.tsv; printf "run\trep\texit\twall_s\tuser_s\tmax_rss_kib\tout_md5\tsupport_md5\n" > $TSV
log "start joint: $(wc -l < $BED) regions from $BED; seq $($SEQB --version), joint $($JOINT --version); load $(cut -d' ' -f1-3 /proc/loadavg)"
V=1
run() { # run <name> <rep> <binary> <impg refine args...>
  local name=$1 rep=$2 bin=$3; shift 3
  local p=$O/$name.rep$rep rc=0
  log "run $name rep $rep: $bin refine $*"
  /usr/bin/time -f '%e\t%U\t%M' -o $p.time taskset -c $CORES $bin refine "$@" -b $BED -d $D --pansn-mode haplotype \
    --support-output $p.support.bed -t $THREADS -v $V > $p.tsv 2> $p.err || rc=$?
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" $name $rep $rc "$(tail -1 $p.time)" "$(md5sum < $p.tsv | cut -d' ' -f1)" "$(md5sum < $p.support.bed | cut -d' ' -f1)" >> $TSV
  log "end $name rep $rep: exit $rc, $(($(wc -l < $p.tsv) - 1)) rows, $(wc -l < $p.support.bed) support rows"
  [ $rc -eq 0 ]
}
for rep in 1 2 3; do
  for b in seq joint; do
    [ $b = seq ] && bin=$SEQB || bin=$JOINT
    run $b.syng $rep $bin -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP
    run $b.paf.cer $rep $bin -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER
    run $b.paf.all $rep $bin -a $PAF -i $IDX --sequence-files $FA
  done
done
# One more joint run per input at debug level (-v 2), for the number of (left, right) pairs each region evaluated
V=2
run joint.syng debug $JOINT -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP
run joint.paf.cer debug $JOINT -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER
run joint.paf.all debug $JOINT -a $PAF -i $IDX --sequence-files $FA
for s in syng paf.cer paf.all; do
  grep -o 'Evaluated [0-9]* of [0-9]* flank pairs for region .*' $O/joint.$s.repdebug.err | sed "s/^/$s\t/" > $O/joint.$s.pairs.txt
  log "joint.$s: $(wc -l < $O/joint.$s.pairs.txt) regions searched, $(awk '{e += $3; t += $5} END {print e " of " t}' $O/joint.$s.pairs.txt) pairs evaluated"
done
for r in {seq,joint}.{syng,paf.cer,paf.all}; do
  for rep in 2 3; do
    cmp $O/$r.rep1.tsv $O/$r.rep$rep.tsv && cmp $O/$r.rep1.support.bed $O/$r.rep$rep.support.bed
  done
  cp $O/$r.rep1.tsv $O/$r.tsv; cp $O/$r.rep1.support.bed $O/$r.support.bed
  log "$r: 3 repeats identical; median wall $(awk -F'\t' -v r=$r '$1 == r && $2 != "debug" {print $4}' $TSV | sort -n | sed -n 2p) s, median user $(awk -F'\t' -v r=$r '$1 == r && $2 != "debug" {print $5}' $TSV | sort -n | sed -n 2p) s"
done
for s in syng paf.cer paf.all; do
  python3 -I $W/scripts/compare.py $O/compare.$s.tsv $O seq.$s joint.$s
done
column -t $TSV
log "end joint; load $(cut -d' ' -f1-3 /proc/loadavg)"
