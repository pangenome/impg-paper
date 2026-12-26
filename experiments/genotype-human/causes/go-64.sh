# SYNG with the label correction on the 64 HGSVC people (CMRG and SV regions), after two controls with the old program (every file equal to the original), then the scores
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; M=/moosefs/guarracino/impg-paper; export IMPG=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-unassigned/target/release/impg
ALL="chr16 chr9 chr11 chr20 chr15 chr22 chr12 chr17 chr19 chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr10 chr13 chr14 chr18 chr21"
for x in cmrg-hgsvc:chr22:$M/genotype-human-cross/cmrg-hgsvc sv-hgsvc:chr21:$M/genotype-human-sv; do IFS=: read -r t c o <<< "$x"
  until grep -q ' end: 64 calls files of 64' ctl.$t/run.log; do sleep 10; done
  for f in ctl.$t/all/run/syng/$c/*.calls.tsv; do cmp "$f" "$o/out/tux07/run/syng/$c/${f##*/}"; done; echo "control $t: 64 of 64 files equal"
done
run() { TEST=$1 bash 110-syng-options.sh $PWD/un64.$1 $2 "$ALL" > un64.$1.log 2>&1; SVOX=$PWD/un64.$1 bash scripts2/103-score-run.sh $1 syng $PWD/un64 32 > un64.$1.score.log 2>&1; }
run cmrg-hgsvc 16 & a=$!; run sv-hgsvc 14 & b=$!; wait $a; wait $b; echo all done
