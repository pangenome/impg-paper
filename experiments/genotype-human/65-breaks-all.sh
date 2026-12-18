#!/usr/bin/env bash
# Overlapping FastGA breaks in all 326 regions of the pilot: per region, the graph.fair sequences (impg query -o fasta with the 32-fair.sh
# query flags), the FastGA PAF (impg align --format paf, impg's default aligner and filter, as the case regions in fga-case), then
# 61-paf-validate.py on that PAF and on the pafchainer output (60-paf-chain-tags.py 1000 10000). tux06, impg fa5e9760 (fair-run wrapper).
# A first run with the unmodified pafchainer (aca02fc) segfaulted in 128 regions (concurrent .fai builds), which this script did not catch; we reran
# the tags, pafchainer and checks with the fix/chain-checks build (local branch, 0eedae5) on the same PAFs after removing reg/*/row.tsv.
# Usage: 65-breaks-all.sh PAFCHAINER CORES JOBS   (writes OUT/breaks.tsv: region, then the 61-paf-validate.py columns for default and chained)
# Run on tux06 and octopus01 under the earlier names 53-paf-chain-tags.py, 54-paf-validate.py, 55-pafchainer-case.sh, 56-yeast-pafchainer.sh, 57-gfa-loops.py, 58-breaks-all.sh (renamed: 53-57 were taken by the holdout scripts).
set -euxo pipefail
PCH=$1; CPUS=$2; NJ=$3
L=/scratch/guarracino/tmp/impg-paper/fair-tux; S=$L/scripts; B=$L/wrap/impg; W=$L/in; R=$W/cosigt-run/results
OUT=/scratch/guarracino/tmp/impg-paper/pafchainer/breaks; mkdir -p $OUT/reg
export L S B W R OUT PCH FLAG=$R/metadata/flagger/flagger_blacklist.bed
one() {
  set -euo pipefail; r=$1; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; O=$OUT/reg/$r; mkdir -p $O; cd $O
  [ -s row.tsv ] && return 0
  echo "[$(date -Is)] start $r" >&2
  if [ ! -s aln/alignments.paf ]; then   # a rerun keeps the sequences and the FastGA PAF of an earlier run
  $B query -a $R/minimap2/$C/$C.paf.gz -i $L/fair/impgwk/$C/$C.impg -r "grch38#1#$C:$ST-$EN" --no-merge --exclude-bed $FLAG --pair-merge 200000 --span-flanks 1000 \
    --sequence-files $W/partitions/$C.fa.gz $W/graph-ref/$C.grch38.fa.gz -o fasta --force-large-region -O seqs.fa -t 8 > query.log 2>&1
  $B align --sequence-files seqs.fa --format paf -o aln --temp-dir $O -t 8 > align.log 2>&1; fi
  python3 -I $S/60-paf-chain-tags.py aln/alignments.paf 1000 10000 > tagged.paf 2> tags.log
  rm -f tagged.paf.cidx; $PCH -p tagged.paf -q seqs.fa -t seqs.fa --threads 8 -o chained.paf 2> pafchainer.log
  a=$(python3 -I $S/61-paf-validate.py seqs.fa aln/alignments.paf default 2>> validate.log | cut -f2-)
  b=$(python3 -I $S/61-paf-validate.py seqs.fa chained.paf chained 2>> validate.log | cut -f2-)
  printf '%s\t%s\t%s\n' "$r" "$a" "$b" > row.tsv; rm -f tagged.paf* seqs.fa.fai.tmp
  echo "[$(date -Is)] end $r: $(cat row.tsv)" >&2
}
export -f one
echo "[$(date -Is)] start: $(wc -l < $W/scripts/resources/cmrgs_refined.hprcy1.bed) regions, cores $CPUS, $NJ jobs x 8 threads, impg $($B --version 2>/dev/null)" >&2
awk '{print $1 "_" $2 "_" $3}' $W/scripts/resources/cmrgs_refined.hprcy1.bed | taskset -c $CPUS xargs -P $NJ -I{} bash -c 'bash -c "one {}" 2> $OUT/reg/{}.log || echo "{} failed $?" >&2'   # one in its own bash: set -e is off in a function under ||
{ printf 'region\trecords\tgroups\tgroups_2plus\toverlapping_breaks\tbp_aligned_twice\tbad_records\tbad_reasons\tchained_records\tchained_groups\tchained_groups_2plus\tchained_overlapping_breaks\tchained_bp_aligned_twice\tchained_bad_records\tchained_bad_reasons\n'
  cat $OUT/reg/*/row.tsv; } > $OUT/breaks.tsv
echo "[$(date -Is)] end: $(($(wc -l < $OUT/breaks.tsv) - 1)) of 326 regions in $OUT/breaks.tsv" >&2
