#!/usr/bin/env bash
# One command `impg genotype` (new) against `impg genotype-infer` of impg e311b66 (old) on human SYNG inputs: 326 CMRG regions, HGSVC panel, 5 people, 30X, same reads, index, pack, GAF and options (best 200 candidates).
#   push     lambda01: the two binaries to M
#   submit   octopus01: one array job, 22 chromosomes, tux06
#   task C   maps the reads once, runs old and new in turn
#   table    files and rows that are equal, time and memory
set -euxo pipefail
R=/moosefs/guarracino/impg-paper; M=$R/genotype-human-onecmd; H=$R/genotype-human-holdout/lib; W=/scratch/guarracino/tmp/impg-paper/syngeq; Q=$R/genotype-human-cross/cmrg-hgsvc
P="HG00096 HG00171 HG00268 HG00358 HG00512"
case $1 in
push) mkdir -p $M/logs $M/scripts $M/syngeq; cp /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/idxsize/A/target/release/impg $M/old; cp $0 $M/scripts/; md5sum $M/old $M/new;;
submit) sbatch --parsable -p tux -w tux06 -c 12 --mem 50G -t 6:00:00 --array 1-22%5 -J syngeq -o $M/logs/syngeq.%a.log --wrap "bash $M/scripts/116-syng-equal.sh task chr\$SLURM_ARRAY_TASK_ID";;
task) export C=$2 M W R Q H; export A=$R/genotype-human-new/cmrg-new/graphs/syng/$C L=$Q/out/tux07/run/syng/$C; mkdir -p $W/$C $M/syngeq/$C; hostname
  for v in old new; do cp $M/$v $W/$C/$v.bin
    printf '#!/bin/bash\nexec singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s PATH=/usr/bin:/bin %s "$@"\n' $H $W/$C/$v.bin > $W/$C/$v; chmod +x $W/$C/$v; done
  echo $P | tr ' ' '\n' | xargs -P 3 -I{} bash -c 'set -euo pipefail; s={}; d=$W/$C; o=$M/syngeq/$C; [ ! -s $o/$s.done ] || exit 0
    sed "s|.*/|$Q/recruit/$s/|" $L/$s.reads.list | xargs zcat | awk "/^>/ {h = \$0; next} {k = h \"\t\" \$0; if (!(k in seen)) {seen[k] = 1; print h; print \$0}}" > $d/$s.fa
    $d/new map -a $A/panel -q $d/$s.fa -o proj -O $d/$s.proj -t 4 2> $o/$s.map.log
    /usr/bin/time -f "%e %M" -o $o/$s.old.time $d/old genotype-infer -a $A/panel --proj $d/$s.proj --target-bed $A/targets.bed --stitch none -t 4 -O $o/$s.old.tsv 2> $o/$s.old.log
    /usr/bin/time -f "%e %M" -o $o/$s.new.time $d/new genotype -a $A/panel --proj $d/$s.proj --target-bed $A/targets.bed --candidate-top-k 200 -t 4 -O $o/$s.new.tsv 2> $o/$s.new.log
    rm $d/$s.fa $d/$s.proj/manifest.json $d/$s.proj/sample.pack $d/$s.proj/reads.gaf.zst; rmdir $d/$s.proj; echo 0 > $o/$s.done'
  echo "end $C $(ls $M/syngeq/$C/*.done | wc -l)";;
table) cd $M/syngeq; for f in */*.old.tsv; do g=${f%.old.tsv}; n=$(grep -vc '^#' $f); cmp -s <(grep -v '^#' $f) <(grep -v '^#' $g.new.tsv) && r=same || r=DIFFERENT; echo "$r $n $(cat $g.old.time) $(cat $g.new.time) $g"; done | awk '{n[$1]++; r[$1] += $2; a += $3; b += $5; if ($4 > c) c = $4; if ($6 > d) d = $6; if ($1 != "same") print} END {for (k in n) print k, n[k], "files", r[k], "rows"; print "old", a, "s", c, "KiB max, new", b, "s", d, "KiB max"}';;
esac
