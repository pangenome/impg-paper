# SYNG with --max-outside-ratio 0.2 (best on the new people) on the two holdout tests with the same panel: 64 people, CMRG and SV regions, against the calls of 5fac78a (un64/)
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; export IMPG=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-ratio/target/release/impg RATIOS=0.2
for t in cmrg-hgsvc sv-hgsvc; do
  C="chr16 chr9 chr11 chr20 chr15 chr22 chr12 chr17 chr19 chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr10 chr13 chr14 chr18 chr21"
  TEST=$t bash ratio-scan.sh $PWD/ratio64/$t 32 "$C" > ratio64.$t.log 2>&1
  SVOX=$PWD/ratio64/$t/0.2 bash scripts2/103-score-run.sh $t syng $PWD/ratio64/$t.score 30 > ratio64.$t.score.log 2>&1; echo "scored $t"; done
echo all done
