#!/usr/bin/env bash
# impg refine (--pansn-mode haplotype, -d 10k, defaults otherwise) on the 20 regions of out/regions.bed:
#   syng      fix build on the yeast12-cer SYNG index (--syng-max-chain-gap 30000)
#   paf.cer   fix build on the FastGA PAF of yeast12, support counted on the 7 S. cerevisiae haplotypes only (--subset-sequence-list)
#   paf.all   fix build on the same PAF, all 12 haplotypes
#   base.paf.cer, base.paf.all   the same two PAF runs with impg main, to check that the branch leaves the alignment path unchanged
# Each run writes the refine table, the support BED, stderr, and a line in out/compare/runs.tsv (exit, wall s, peak RSS KiB).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$W/out/compare; mkdir -p $O
BED=$W/out/regions.bed
TSV=$O/runs.tsv; printf "run\texit\twall_s\tuser_s\tmax_rss_kib\tout_md5\tsupport_md5\n" > $TSV
log "start compare: $(wc -l < $BED) regions from $BED; fix $($FIX --version), base $($BASE --version)"
run() { # run <name> <binary> <impg refine args...>
  local name=$1 bin=$2; shift 2
  log "run $name: $bin refine $*"
  local rc=0
  /usr/bin/time -f '%e\t%U\t%M' -o $O/$name.time taskset -c $CORES $bin refine "$@" -b $BED -d $D --pansn-mode haplotype \
    --support-output $O/$name.support.bed -t $THREADS -v 1 > $O/$name.tsv 2> $O/$name.err || rc=$?
  printf "%s\t%s\t%s\t%s\t%s\n" $name $rc "$(tail -1 $O/$name.time)" "$(md5sum < $O/$name.tsv | cut -d' ' -f1)" "$(md5sum < $O/$name.support.bed | cut -d' ' -f1)" >> $TSV
  log "end $name: exit $rc, $(($(wc -l < $O/$name.tsv) - 1)) rows, $(wc -l < $O/$name.support.bed) support rows"
  [ $rc -eq 0 ]
}
run syng $FIX -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP
run paf.cer $FIX -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER
run paf.all $FIX -a $PAF -i $IDX --sequence-files $FA
run base.paf.cer $BASE -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER
run base.paf.all $BASE -a $PAF -i $IDX --sequence-files $FA
for s in paf.cer paf.all; do
  cmp $O/$s.tsv $O/base.$s.tsv && cmp $O/$s.support.bed $O/base.$s.support.bed
  log "$s: fix and base outputs identical"
done
column -t $TSV
log "end compare"
