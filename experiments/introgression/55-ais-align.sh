#!/bin/bash
# AIS part of the confirmed truth (README "Confirmed truth", Part 1): all-pairs alignment of the ais panel (23 haplotypes) with one variant
# of 25-detect-align.sh (same impg builds and arguments), impg index, and impg untangle -w 100 -n 0 of AIS#1 and AIS#2 against every other
# indexed contig. Writes done-file $D/55.done with the exit status.
# Usage: 55-ais-align.sh VARIANT   (def, hs11 or wfmash70)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1
IA=$IMPG
case $v in
  hs11)     args="--aligner fastga --fastga-haplotype-seeds --num-mappings 1:1" ;;
  wfmash70) args="--aligner wfmash --map-pct-identity 70" ;;
  def)      args=""; IA=$ROOT/impg-6546e0a/target/release/impg ;;
  *) echo "unknown variant $v" >&2; exit 1 ;;
esac
D=$W/opt/detect/$v/ais
P=$W/opt/panels/ais
mkdir -p $D
trap 'echo $? > $D/55.done' EXIT
log "start: ais panel, variant $v, $IA align $args"
/usr/bin/time -v -o $D/align.time $IA align --sequence-files $P/ais.fa --format paf $args --sparsify none -o $D/aln --temp-dir $TMPDIR -t $T -v 2 > $D/align.log 2>&1
grep -E 'Elapsed|Maximum resident|Exit status' $D/align.time >&2
PAF=$D/aln/alignments.paf
log "$v: PAF $(wc -l < $PAF) records"
/usr/bin/time -v -o $D/index.time $IMPG index -a $PAF -i $D/ais.impg -t $T > $D/index.log 2>&1
cut -f1,6 $PAF | tr '\t' '\n' | sort -u > $D/indexed.txt
a=$(awk -F'\t' '$1=="w100"{print $3}' $S/untangle_configs.tsv)
[ -n "$a" ]
O=$D/untangle/w100/untangle; mkdir -p $O
for h in AIS#1 AIS#2; do
  n=${h/\#/-}
  grep "^$h#" $D/indexed.txt > $O/$n.q.txt
  grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
  log "$v $h: $(wc -l < $O/$n.q.txt) query contigs, $(wc -l < $O/$n.r.txt) target contigs"
  /usr/bin/time -v -o $O/$n.time $IMPG untangle -a $PAF -i $D/ais.impg --sequence-files $P/ais.fa -Q $O/$n.q.txt -R $O/$n.r.txt $a -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
  log "$v w100 $h: $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
done
log "end"
