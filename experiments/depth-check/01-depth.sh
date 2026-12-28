#!/usr/bin/env bash
# impg depth with the command of the paper (yeast235/07-fig5.sh line 30 before commit ea7e699) and impg 46ffa18, as statistics (summary and the anchor of every row) and as rows (the range of every sample):
# paper (default merge tolerance 0.05), nomerge (merge tolerance 0), and noref (merge tolerance 0, no --ref), statistics only.
# Usage: sbatch -p allnodes -w octopus02 -c 8 --mem 60G --wrap "bash 01-depth.sh"
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input
I=/moosefs/guarracino/tools/impg-main-46ffa18/impg; D=$W/depth; mkdir -p "$D"; cd "$D"
trap 'touch "$W/01.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start on $(hostname), $("$I" --version), $(cat "$(dirname $I)/BUILD.txt"), PAF $(stat -c %s $IN/sub48.paf) bytes, $(wc -l < $IN/sub48.paf) records"
sha256sum $IN/sub48.fa $IN/sub48.paf >&2
echo "$IN/sub48.fa.fai" > fai.list
"$I" index -a $IN/sub48.paf -i sub48.impg --sequence-files $IN/sub48.fa -f -t 8 2> index.log
depth() { "$I" depth -a $IN/sub48.paf -i sub48.impg --window-size 10000 --fai-list fai.list -t 8 "$@"; }
depth --ref S288C --stats -O paper > paper.stats.log 2>&1
cmp paper.summary.txt $W/paper.depth.summary.txt
log "summary equal to experiments/sub48/results/depth.summary.txt of commit 9265100"
depth --ref S288C -O paper > paper.rows.log 2>&1
depth --ref S288C --merge-tolerance 0 --stats -O nomerge > nomerge.stats.log 2>&1
depth --ref S288C --merge-tolerance 0 -O nomerge > nomerge.rows.log 2>&1
depth --merge-tolerance 0 --stats -O noref > noref.stats.log 2>&1
for m in paper nomerge; do [ "$(cat $m.depth[0-9]*.bed | wc -l)" = $(($(wc -l < $m.depth.tsv) - 1)) ]; log "$m: $(($(wc -l < $m.depth.tsv) - 1)) rows"; done
log "end"; touch "$W/01.done"
