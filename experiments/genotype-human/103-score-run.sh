#!/usr/bin/env bash
# Scores of one complete run on lambda01 (07-score.py), so that each tool is scored when its job ends. Then 99-sv-tables.py on the files of all tools.
# Usage: 103-score-run.sh TEST cosigt|fastga|wfmash|syng OUT_DIR THREADS [REGION...]   (TEST of tests.sh, calls in $SV/out)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); export TEST=$1; a=$2; O=$3; T=$4; shift 4; source "$S0/tests.sh"
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; k=$TEST.$a; W=$O/$k; mkdir -p "$W/fair/score" "$W/cosigt-run"
rm -f "$O/$k.done"; trap 'echo "failed line $LINENO" > "$O/$k.done"' ERR
n=$((NR * NS)); f='*.cos.tsv'; l=x.$a; X=graph.x.$a=x.$a
case $a in
cosigt) t=cosigt; f='*.cosigt_genotype.tsv'; l=cosigt; X="";;   # 07-score.py reads fair/cosigt as cosigt.fair
fastga) t=impgd;; wfmash) t=impgw;;
syng) t=syng; f='*.default.calls.tsv'; X=syng.x=syng:x.syng/default; n=$((NS * $(cut -f1 "$BED" | sort -u | wc -l)));; esac
d=$(ls -d "$SV"/out/*/run/$t); [ "$(find "$d" -name "$f" | wc -l)" -eq "$n" ]
case $TEST in *-hgsvc) P=$SVH/partitions;; *-hprc) P=$B/genotype-human/partitions;; esac
ln -sfn "$P" "$W/partitions"; ln -sfn "$SV/cosigt-run/results" "$W/cosigt-run/results"; ln -sfn "$B/genotype-human/containers" "$W/containers"; ln -sfn "$d" "$W/fair/$l"
export FULL=1 FAIR=1 SCORE_W=$W SCORE_BED=$BED SCORE_PUB=$PUB FAIR_EXTRA=$X FULL_SAMPLES="$(echo $SAMPLES)"
taskset -c 64-127,192-255 nice -n 5 python3 -I "$S0/07-score.py" "$O/$k.score.tsv" "$T" "$@" 2> "$O/$k.score.log"
echo 0 > "$O/$k.done"
