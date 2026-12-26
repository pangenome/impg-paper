# SYNG with --max-outside-ratio 0.05 0.2 0.5 1 on the 34 new people (and 2 relatives), after a control: ratio 0 on chr22 must equal the calls of the label correction
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; source ../../env.sh; B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-ratio
cd $B; date; taskset -c 64-127,192-255 nice -n 5 cargo build --release -j 60; taskset -c 64-127,192-255 nice -n 5 cargo test --release -j 60 --lib genotype 2>&1 | tail -5; date; cd - > /dev/null
export IMPG=$B/target/release/impg TEST=cmrg-new
RATIOS=0 bash ratio-scan.sh $PWD/ratio.ctl 32 chr22 > ratio.ctl.log 2>&1
for f in ratio.ctl/0/all/run/syng/chr22/*.calls.tsv; do cmp $f opt.unassigned/all/run/syng/chr22/${f##*/}; done; echo "control: $(ls ratio.ctl/0/all/run/syng/chr22/*.calls.tsv | wc -l) files equal"
RATIOS="0.05 0.2 0.5 1" bash ratio-scan.sh $PWD/ratio 32 "chr16 chr9 chr11 chr20 chr15 chr22 chr12 chr17 chr19 chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr10 chr13 chr14 chr18 chr21" > ratio.log 2>&1
for r in 0.05 0.2 0.5 1; do SVOX=$PWD/ratio/$r bash scripts2/103-score-run.sh cmrg-new syng $PWD/ratio/$r.score 30 > ratio/$r.score.log 2>&1 & done; wait
ls ratio/*.score/cmrg-new.syng.done | wc -l; echo all done
