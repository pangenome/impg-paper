#!/bin/bash
# All-pairs alignments of the ctl panel (21 haplotypes) with other impg align settings, for detection (user 2026-12-11):
#   hs:       FastGA with --fastga-haplotype-seeds (seeds per target haplotype)
#   nofilter: FastGA with --no-filter (impg align otherwise keeps 179,114 of 280,167 FastGA records on ctl)
#   wfmash70: wfmash with --map-pct-identity 70
#   hs11:     FastGA with --fastga-haplotype-seeds --num-mappings 1:1
#   wfmash70_11: wfmash with --map-pct-identity 70 --num-mappings 1:1
#   def:      plain impg align of impg 6546e0a (new default: FastGA -H -f2, 1:1)
#   def_f10:  impg 6546e0a with --fastga-frequency 10 (hs11 seeds, FastGA -H -f10, 1:1, on the new FastGA)
# Alignment of def and def_f10 with impg 6546e0a, everything else with $IMPG (d98a430), like the other variants.
# then impg index, impg untangle (-n 0) per S. cerevisiae query for the untangle configurations given, and 19-opt-grid-run.sh (panel ctl).
# Usage: 25-detect-align.sh VARIANT [UNTANGLE_CONFIG...]   (default configurations: w1k w500 w2k)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
v=$1; shift
UC="${*:-w1k w500 w2k}"
IA=$IMPG
case $v in
  hs)       args="--aligner fastga --fastga-haplotype-seeds" ;;
  nofilter) args="--aligner fastga --no-filter" ;;
  wfmash70) args="--aligner wfmash --map-pct-identity 70" ;;
  hs11)     args="--aligner fastga --fastga-haplotype-seeds --num-mappings 1:1" ;;
  wfmash70_11) args="--aligner wfmash --map-pct-identity 70 --num-mappings 1:1" ;;
  def)      args=""; IA=$ROOT/impg-6546e0a/target/release/impg ;;
  def_f10)  args="--fastga-frequency 10"; IA=$ROOT/impg-6546e0a/target/release/impg ;;
  *) echo "unknown variant $v" >&2; exit 1 ;;
esac
D=$W/opt/detect/$v
P=$W/opt/panels/ctl
mkdir -p $D
log "start: variant $v, $IA align $args, untangle configurations $UC"
/usr/bin/time -v -o $D/align.time $IA align --sequence-files $P/ctl.fa --format paf $args --sparsify none -o $D/aln --temp-dir $TMPDIR -t $T -v 2 > $D/align.log 2>&1
grep -E 'Elapsed|Maximum resident|Exit status' $D/align.time >&2
PAF=$D/aln/alignments.paf
log "$v: PAF $(wc -l < $PAF) records (ctl FastGA default: 179114)"
/usr/bin/time -v -o $D/index.time $IMPG index -a $PAF -i $D/ctl.impg -t $T > $D/index.log 2>&1
cut -f1,6 $PAF | tr '\t' '\n' | sort -u > $D/indexed.txt
for u in $UC; do
  a=$(awk -F'\t' -v u=$u '$1==u{print $3}' $S/untangle_configs.tsv)
  [ -n "$a" ]
  O=$D/untangle/ctl/$u/untangle; mkdir -p $O
  for h in $(awk -F'\t' '$2=="Saccharomyces cerevisiae"{print $1}' $P/ctl.species.tsv); do
    n=${h/\#/-}
    grep "^$h#" $D/indexed.txt > $O/$n.q.txt
    grep -v "^$h#" $D/indexed.txt > $O/$n.r.txt
    /usr/bin/time -v -o $O/$n.time $IMPG untangle -a $PAF -i $D/ctl.impg --sequence-files $P/ctl.fa -Q $O/$n.q.txt -R $O/$n.r.txt $a -n 0 -t $T > $O/$n.bedpe 2> $O/$n.log
    log "$v $u $h: $(grep -vc '^#' $O/$n.bedpe) BEDPE rows"
  done
done
$S/19-opt-grid-run.sh $D/untangle $D/grid ctl
log "end"
