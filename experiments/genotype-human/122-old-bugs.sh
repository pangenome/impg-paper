#!/usr/bin/env bash
# Do the older bugs of `impg genotype` change the human calls with SYNG? impg main 5816381 (old) against the same with the tested fixes (branch try/genotype-old-bugs, not in impg): new weights the nodes as before, new1 adds 1 to every node weight.
# 326 CMRG regions, 38 people, 30X, the indexes, packs and GAFs of the 38-person run on tux09 (91-full38.sh). The old calls must equal the stored ones.
#   push     lambda01: the two binaries and this script to M
#   submit   octopus01: one job, tux09
#   task     24 runs at a time, 4 threads each
#   compare  calls that change, by person and region
#   score    lambda01: haplotypes with QV > 33 (103-score-run.sh)
set -euxo pipefail
M=/moosefs/guarracino/impg-paper/genotype-human-oldbugs; B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; L=/scratch/guarracino/tmp/impg-paper/holdout; H=/moosefs/guarracino/impg-paper/genotype-human-holdout/lib
case $1 in
push) mkdir -p $M/bin $M/scripts $M/logs; cp $B/onecmd/T4/target/release/impg $M/bin/old; cp $B/onecmd/T5/target/release/impg $M/bin/new; cp $0 $M/scripts/; md5sum $M/bin/*;;
submit) sbatch --parsable -p tux -w tux09 --exclusive -t 12:00:00 -J oldbugs -o $M/logs/task.log --wrap "bash $M/scripts/122-old-bugs.sh task";;
task) export N=$L/r38/run/syng W=$L/oldbugs M H; mkdir -p $W; cp $M/bin/old $M/bin/new $W/; date; hostname
  for v in old new new1; do for c in $(ls $N); do for g in $N/$c/*.gaf; do s=$(basename $g .gaf); echo "$v $c $s"; done; done; done > $W/jobs; wc -l $W/jobs
  xargs -a $W/jobs -P 24 -L 1 bash -c 'set -euo pipefail; v=$0 c=$1 s=$2; o=$M/$v/all/run/syng/$c; mkdir -p $o; [ ! -s $o/$s.done ] || exit 0; b=${v%1}; w=0; [ $v != new1 ] || w=1
    singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=$H PATH=/usr/bin:/bin CHK_W=$w $W/$b genotype -a $N/$c/panel -p $N/$c/$s.pack --gaf $N/$c/$s.gaf --target-bed $N/$c/targets.bed -t 4 -O $o/$s.default.calls.tsv 2> $o/$s.log
    [ $v != old ] || { cmp -s <(grep -v "^#" $N/$c/$s.default.calls.tsv) <(grep -v "^#" $o/$s.default.calls.tsv) && echo "same as stored" || echo "DIFFERENT $c $s"; } > $o/$s.stored; echo 0 > $o/$s.done'
  for v in old new new1; do echo "$v $(ls $M/$v/all/run/syng/*/*.done | wc -l)"; done; cat $M/old/all/run/syng/*/*.stored | cut -d' ' -f1-3 | sort | uniq -c | sort -rn | head; date; echo "all done";;
compare) cd $M; for v in new new1; do for f in old/all/run/syng/*/*.default.calls.tsv; do g=$v/${f#old/}; paste <(grep -v '^#' $f) <(grep -v '^#' $g) | awk -F'\t' -v v=$v -v s=$(basename $f .default.calls.tsv) '{k=NF/2; n++; for (i=1;i<=k;i++) if ($i != $(k+i)) {d++; print v, s, $1 > "/dev/stderr"; break}} END {print v, n+0, d+0}'; done; done 2> changed.txt | awk '{n[$1]+=$2; d[$1]+=$3} END {for (k in n) print k, n[k] " rows", d[k] " changed"}';;
score) cd $B/rescore/new; mkdir -p oldbugs; for v in old new new1; do SVOX=$M/$v bash scripts2/103-score-run.sh cmrg-hprc syng oldbugs/$v 24 > oldbugs/$v.log 2>&1; done;;
esac
