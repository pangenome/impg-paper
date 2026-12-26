# after the build: SYNG with the corrected program on the 36 people and 22 chromosomes, then the scores
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; U=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-unassigned
until [ -s $U/un.done ]; do pgrep -f build-un.sh > /dev/null || { [ -s $U/un.done ] || exit 1; }; sleep 5; done
grep -q 'test result: ok' build-un.log; ! grep -q 'FAILED' build-un.log
IMPG=$U/target/release/impg bash 110-syng-options.sh $PWD/opt.unassigned 14 "chr16 chr9 chr11 chr20 chr15 chr22 chr12 chr17 chr19 chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr10 chr13 chr14 chr18 chr21"
grep -q '792 calls files of 792' opt.unassigned/run.log
SVOX=$PWD/opt.unassigned bash scripts2/103-score-run.sh cmrg-new syng $PWD/unassigned 48
