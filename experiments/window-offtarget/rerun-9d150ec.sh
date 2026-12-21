#!/usr/bin/env bash
# Rerun the 129 S288C#0 100 kb tile syng queries of yeast11 (fraction 0, -d 0, no -x, -t 1) with impg 9d150ec on lambda01, cores 64-127.
# The old yeast11.fa and index are deleted: rebuild yeast11.fa from yeast.fa (same recipe as yeast235/scripts/01-input.sh), check its .fai
# against the old copy, then build the syng index with default parameters (same defaults k=8, w=55 in 9f45c01 and 9d150ec).
# Usage: rerun-9d150ec.sh   (writes W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/window-offtarget-9d150ec)
set -euxo pipefail
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
OLD=$B/ci-tmp/window-offtarget
W=$B/ci-tmp/window-offtarget-9d150ec
IMPG=$B/impg-9d150ec/target/release/impg
TS="taskset -c 64-127"
log() { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p $W/data $W/out/syng $W/tmp
export TMPDIR=$W/tmp
log "impg $(git -C $B/impg-9d150ec rev-parse HEAD), status lines $(git -C $B/impg-9d150ec status --short | wc -l)"
test "$(git -C $B/impg-9d150ec rev-parse HEAD)" = 9d150eceb12466aadcfa43a4e135ab757fd69c43
log "start yeast11.fa"
cut -f1 $OLD/yeast11.fa.fai > $W/data/yeast11.contigs.txt
samtools faidx $B/input/yeast.fa -r $W/data/yeast11.contigs.txt > $W/data/yeast11.fa
samtools faidx $W/data/yeast11.fa
cmp $W/data/yeast11.fa.fai $OLD/yeast11.fa.fai
log "yeast11.fa: $(wc -l < $W/data/yeast11.fa.fai) contigs, $(awk '{s+=$2} END{print s}' $W/data/yeast11.fa.fai) bp, .fai identical to the old one"
log "start index"
$TS /usr/bin/time -v -o $W/data/index.time $IMPG syng -f $W/data/yeast11.fa -o $W/data/yeast11.syng -t 32 -v 1 > $W/data/index.log 2>&1
grep -E "Elapsed|Maximum resident|Exit status" $W/data/index.time
log "end index"
log "start queries"
awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' $OLD/windows.tsv > $W/tiles.tsv
test "$(wc -l < $W/tiles.tsv)" -eq 129
$TS xargs -P 32 -L 1 bash -c "/usr/bin/time -v $IMPG query -a $W/data/yeast11.syng -r \"\$1\" -o bed -d 0 --sequence-files $W/data/yeast11.fa -t 1 --syng-seed-drop-top-fraction 0 > $W/out/syng/\$0.bed 2> $W/out/syng/\$0.err" < $W/tiles.tsv
log "end queries: $(ls $W/out/syng/*.bed | wc -l) files, $(cat $W/out/syng/*.bed | wc -l) rows, non-zero exits $(grep -L 'Exit status: 0' $W/out/syng/*.err | wc -l)"
touch $W/run.done
