#!/usr/bin/env bash
# The final binary of `impg genotype` (tree T4) on the human SYNG inputs of 116-syng-equal.sh, on lambda01, against the calls of impg e311b66 (326 CMRG regions, 5 people)
set -euxo pipefail
R=/moosefs/guarracino/impg-paper; export M=$R/genotype-human-onecmd/syngeq Q=$R/genotype-human-cross/cmrg-hgsvc G=$R/genotype-human-new/cmrg-new/graphs/syng
C=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/onecmd; export I=$C/T4/target/release/impg W=$C/syngeq8 LD_LIBRARY_PATH=/mnt/nvme3n1/guarracino/impg-paper/yeast235/deps/prefix/lib; mkdir -p $W
for c in $(seq 1 22); do for s in HG00096 HG00171 HG00268 HG00358 HG00512; do echo chr$c $s; done; done | taskset -c 64-127,192-255 nice -n 10 xargs -P ${1:-20} -L 1 bash -c 'set -euo pipefail; c=$0; s=$1; o=$W/$c.$s; [ ! -s $o.done ] || exit 0
  sed "s|.*/|$Q/recruit/$s/|" $Q/out/tux07/run/syng/$c/$s.reads.list | xargs zcat | awk "/^>/ {h = \$0; next} {k = h \"\t\" \$0; if (!(k in seen)) {seen[k] = 1; print h; print \$0}}" > $o.fa
  $I map -a $G/$c/panel -q $o.fa -o proj -O $o.proj -t 4 2> $o.map.log
  $I genotype -a $G/$c/panel --proj $o.proj --target-bed $G/$c/targets.bed --candidate-top-k 200 -t 4 -O $o.new.tsv 2> $o.new.log
  rm -r $o.fa $o.proj; cmp -s <(grep -v "^#" $o.new.tsv) <(grep -v "^#" $M/$c/$s.old.tsv) && r=same || r=DIFFERENT; echo "$r $(grep -vc "^#" $o.new.tsv)" > $o.done'
cat $W/*.done | awk '{n[$1]++; r[$1]+=$2} END {for (k in n) print k, n[k] " files", r[k] " rows"}'; echo "end $(ls $W/*.done | wc -l)"
