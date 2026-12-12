#!/usr/bin/env bash
# Reverse-strand path check on every graph caller, with synthetic data where sequence B holds an inversion
# (B:0-3000 aligns to A on +, B:3000-6000 on -). Usage: repro.sh IMPG OUT
set -euxo pipefail
IMPG=$1; OUT=$2; D=$(cd "$(dirname "$0")" && pwd)
rm -rf $OUT; mkdir -p $OUT; cd $OUT
echo "$(date -Is) impg $IMPG ($($IMPG --version))"
python3 -I $D/make_data.py $OUT/data
# query -d 0 merges the touching B intervals (+ and -) into B:0-6000 before the graph is built
Q=(A:0-6000 B:0-6000 C:0-6000)
: > $OUT/results.tsv
check() {  # check LABEL GFA NAME...
  local label=$1 g=$2; shift 2
  local rc=0; python3 -I $D/check_paths.py $g $OUT/data/seqs.fa "$@" > $OUT/$label.check || rc=$?
  echo -e "$label\texit $rc\t$(cut -f2- $OUT/$label.check)" | tee -a $OUT/results.tsv
}
run() {  # run LABEL CMD... : a failing impg is a result, recorded, not an abort
  local label=$1; shift
  local rc=0; "$@" > $OUT/$label.out 2> $OUT/$label.log || rc=$?
  echo "$(date -Is) $label: exit $rc"
  return $rc
}
for o in gfa:poa gfa:seqwish gfa:pggb gfa:poa:crush gfa:seqwish:crush gfa:pggb:crush; do
  l=query.${o//:/_}
  if run $l $IMPG query -a data/aln.paf -r A:0-6000 -d 0 --sequence-files data/seqs.fa -o $o -t 4; then check $l $OUT/$l.out "${Q[@]}"
  else echo -e "$l\timpg exit nonzero, see $OUT/$l.log" | tee -a $OUT/results.tsv; fi
done
for e in pggb seqwish; do
  l=graph.$e
  if run $l $IMPG graph --sequence-files data/pieces.fa -g $OUT/$l.gfa --gfa-engine $e -t 4; then check $l $OUT/$l.gfa A B:0-3000 B:3000-6000 C
  else echo -e "$l\timpg exit nonzero, see $OUT/$l.log" | tee -a $OUT/results.tsv; fi
done
l=partition.single
if run $l $IMPG partition -a data/aln.paf --sequence-files data/seqs.fa -w 6000 -d 0 -o gfa --gfa-engine pggb:6000 --output-folder $OUT/$l -t 4; then
  check $l $OUT/$l/partitions.gfa $(grep '^P' $OUT/$l/partitions.gfa | cut -f2)
  echo -e "$l\tpaths $(grep -c '^P' $OUT/$l/partitions.gfa): $(grep '^P' $OUT/$l/partitions.gfa | cut -f2 | tr '\n' ' ')" | tee -a $OUT/results.tsv
else echo -e "$l\timpg exit nonzero, see $OUT/$l.log" | tee -a $OUT/results.tsv; fi
l=partition.separate
if run $l $IMPG partition -a data/aln.paf --sequence-files data/seqs.fa -w 6000 -d 0 -o gfa --gfa-engine pggb --separate-files --output-folder $OUT/$l -t 4; then
  for g in $OUT/$l/partition*.gfa; do check $l.$(basename $g .gfa) $g $(grep '^P' $g | cut -f2); echo -e "$l.$(basename $g .gfa)\tpaths $(grep '^P' $g | cut -f2 | tr '\n' ' ')" | tee -a $OUT/results.tsv; done
else echo -e "$l\timpg exit nonzero, see $OUT/$l.log" | tee -a $OUT/results.tsv; fi
touch $OUT/done
