#!/usr/bin/env bash
# Signs of the axes of impg similarity --pca over consecutive windows (--polarize-n-prev 3, the default). (1) The same command 20 times on
# 8 random haplotypes and 20 windows of 1 kb, then with the rule off. (2) signs.py: does the haplotype that sets the sign keep it, on 200 windows
# with every haplotype and on the same windows without haplotype h0 in every second one? Usage: 10-signs.sh
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$W/signs; mkdir -p $O; cd $O; rm -f *
$PY $W/scripts/signs.py make s 20 0; $PY $W/scripts/signs.py make all 200 0; $PY $W/scripts/signs.py make missing 200 1
for n in s all missing; do samtools faidx $n.fa; $IMPG index -a $n.paf -i $n.impg --sequence-files $n.fa -t 1 2> $n.index.log; done
run() { local n=$1; shift; $IMPG similarity -a $n.paf -i $n.impg --sequence-files $n.fa -b $n.bed -d 0 --gfa-engine poa --delim '#' --delim-pos 2 --pca -t 1 "$@"; }
for i in $(seq 20); do run s > on.$i.tsv 2> on.$i.log; run s --polarize-n-prev 0 > off.$i.tsv 2> off.$i.log; done
{ echo -e "test\twindows\tn\tresult\tmeaning"
  echo -e "identical_runs\t20\t20\t$(md5sum on.*.tsv | cut -d' ' -f1 | sort -u | wc -l)\tdifferent outputs of n identical runs"
  echo -e "identical_runs_without_signs\t20\t20\t$(for i in $(seq 20); do tr -d '-' < on.$i.tsv | md5sum; done | sort -u | wc -l)\tdifferent outputs of the same runs after we remove the signs"
  echo -e "identical_runs_rule_off\t20\t20\t$(md5sum off.*.tsv | cut -d' ' -f1 | sort -u | wc -l)\tdifferent outputs of n identical runs with --polarize-n-prev 0"
  for n in all missing; do run $n > $n.pca.tsv 2> $n.pca.log; $PY $W/scripts/signs.py check $n.pca.tsv; done; } | tee $W/tables/signs.tsv
