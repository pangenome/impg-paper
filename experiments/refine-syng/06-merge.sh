#!/usr/bin/env bash
# Refine merge rule: impg main ($NOW) vs main + fix/refine-merge-homolog-axis, on the 20 regions of out/regions.bed.
# For each build (main, merge): refine on SYNG, paf.cer and paf.all as in 03-compare.sh, and on SYNG with --no-merge.
# Then: PAF outputs of the two builds must be byte-identical; compare.py joins the SYNG runs; the widest support range per run.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$W/out/merge; mkdir -p $O
BED=$W/out/regions.bed
TSV=$O/runs.tsv; printf "run\texit\twall_s\tuser_s\tmax_rss_kib\tout_md5\tsupport_md5\n" > $TSV
log "start merge: $(wc -l < $BED) regions from $BED; main $($MAINB --version), merge $($MERGE --version)"
run() { # run <name> <binary> <impg refine args...>
  local name=$1 bin=$2; shift 2
  log "run $name: $bin refine $*"
  local rc=0
  /usr/bin/time -f '%e\t%U\t%M' -o $O/$name.time taskset -c $CORES $bin refine "$@" -b $BED --pansn-mode haplotype \
    --support-output $O/$name.support.bed -t $THREADS -v 1 > $O/$name.tsv 2> $O/$name.err || rc=$?
  printf "%s\t%s\t%s\t%s\t%s\n" $name $rc "$(tail -1 $O/$name.time)" "$(md5sum < $O/$name.tsv | cut -d' ' -f1)" "$(md5sum < $O/$name.support.bed | cut -d' ' -f1)" >> $TSV
  log "end $name: exit $rc, $(($(wc -l < $O/$name.tsv) - 1)) rows, $(wc -l < $O/$name.support.bed) support rows"
  [ $rc -eq 0 ]
}
for b in main merge; do
  [ $b = main ] && bin=$MAINB || bin=$MERGE
  run $b.syng $bin -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP -d $D
  run $b.syng.nomerge $bin -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP --no-merge
  run $b.paf.cer $bin -a $PAF -i $IDX --sequence-files $FA --subset-sequence-list $CER -d $D
  run $b.paf.all $bin -a $PAF -i $IDX --sequence-files $FA -d $D
done
for s in paf.cer paf.all syng.nomerge; do
  if cmp -s $O/main.$s.tsv $O/merge.$s.tsv && cmp -s $O/main.$s.support.bed $O/merge.$s.support.bed; then log "$s: main and merge identical"; else log "$s: main and merge DIFFER"; fi
done
python3 -I $W/scripts/compare.py $O/syng.tsv $O main.syng merge.syng
python3 -I $W/scripts/compare.py $O/syng-paf.tsv $O merge.syng merge.paf.cer
for r in main.syng merge.syng main.syng.nomerge merge.paf.cer; do
  sort -t$'\t' -k3,3nr <(awk -F'\t' -v OFS='\t' '{print $4, $1 ":" $2 "-" $3, $3 - $2}' $O/$r.support.bed) | head -3 | sed "s/^/$r widest\t/" >&2
done
column -t $TSV
log "end merge"
