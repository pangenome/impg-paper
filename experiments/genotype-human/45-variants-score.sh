#!/usr/bin/env bash
# Score the FastGA variants (40-fastga-variants.sh, 42-fastga-wave2.sh) like the fair run.
#   copy HOST TOOL...   on this computer: tux outputs and steps tables to /moosefs (genotype-human-fair-tux/fair), link W/fair/TOOL (TOOL.tux for impg)
#   score               on lambda01 (cores 96-111 when idle): 07-score.py with FAIR_EXTRA into fair/score/fastga.score.tsv (we stopped it, cores busy: 48-score-tux.sh)
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human; M=/moosefs/guarracino/impg-paper/genotype-human-fair-tux/fair
X="graph.fastga.nofilter=impgfn graph.fastga.n22=impgf22 graph.fastga.k101=impgfk graph.fastga.f4=impgff4 graph.fastga.mml1k=impgfm1k graph.fastga.mml5k=impgfm5k graph.fastga.mml1k.k101=impgfmk graph.fair.tux=impg.tux"
case $1 in
copy)
  h=$2; shift 2
  for t in "$@"; do
    ssh $h "cd /scratch/guarracino/tmp/impg-paper/fair-tux/fair && rsync -a $t $M/ && rsync -a steps/$t.*.tsv $M/steps/ && rsync -a logs/$t logs/$t.$h.log logs/$t.$h.done logs/$t.24-39_72-87.failed.tsv $M/logs/"
    ssh $h "cd /scratch/guarracino/tmp/impg-paper/fair-tux/fair && if [ -d broken/$t ]; then mkdir -p $M/broken && rsync -a broken/$t $M/broken/; fi"
    l=$t; [ $t = impg ] && l=impg.tux; ssh lambda01 "[ -e $W/fair/$l ] || ln -s $M/$t $W/fair/$l"
    echo "[$(date -Is)] $h $t: $(ssh lambda01 "ls $W/fair/$l/*/done | wc -l") done jobs, link $W/fair/$l" >&2
  done;;
score)
  cd $W
  FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735" taskset -c 96-111 nice python3 -I scripts/07-score.py fair/score/fastga.score.tsv 16 2> fair/score/fastga.score.log
;;
*) echo "unknown mode $1" >&2; exit 1;;
esac
