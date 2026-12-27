#!/usr/bin/env bash
# Scores of one complete run on lambda01 (07-score.py), so that each tool is scored when its job ends. Then 99-sv-tables.py on the files of all tools.
# Usage: 103-score-run.sh TEST cosigt|fastga|wfmash|syng|loc.VERSION|published OUT_DIR THREADS [REGION...]   (TEST of tests.sh, cmrg-hprc, cmrg-new or sv-new, calls in $SV/out;
# loc.VERSION = Locityper (LOC_GT = another folder of its calls, 120-locityper-signals.sh), crossed tests from 102-locityper-cross.sh, the other two from 104-locityper-slurm.sh)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); export TEST=$1; a=$2; O=$3; T=$4; shift 4; source "$S0/tests.sh"; XC=$X; SVO=${SVOX:-$SVO}   # SVOX = another folder of calls (110-syng-options.sh, 122-old-bugs.sh)
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; k=$TEST.$a; W=$O/$k; mkdir -p "$W/fair/score" "$W/cosigt-run"
failed() { sed 's/\x1b\[[0-9;]*m//g' "$1" | grep -c "ERROR\] Error in locus" || [ $? = 1 ]; }   # regions that Locityper reports as failed, scored as no call
rm -f "$O/$k.done"; trap 'echo "failed line $LINENO" > "$O/$k.done"' ERR
n=$((NR * NS)); f='*.cos.tsv'; l=x.$a; X=graph.x.$a=x.$a
case $a in
cosigt) t=cosigt; f='*.cosigt_genotype.tsv'; l=cosigt; X="";;   # 07-score.py reads fair/cosigt as cosigt.fair
published) X="";;   # new-people tests: only the published calls, scored apart from the tools
fastga) t=impgd;; wfmash) t=impgw;;
loc.*) v=${a#loc.}; X=$a=syng:$l/$v; GT=$B/locityper/$TEST/gt.$v; case $TEST in cmrg-hprc|sv-hgsvc) GT=$MP/genotype-human-locityper/$TEST/gt.$v;; *-new|cmrg-*X) GT=$SV/gt.$v;; esac; GT=${LOC_GT:-$GT};;
syng) t=syng; f='*.default.calls.tsv'; X=syng.x=syng:x.syng/default; n=$((NS * $(cut -f1 "$BED" | sort -u | wc -l)));; esac
case $PANEL in *-hgsvc) P=$SVH/partitions;; *-hprc) P=$B/genotype-human/partitions;; esac
R=$SV/cosigt-run/results; [ "$PANEL" = "$COHORT" ] || { R=$XC/$PANEL/cosigt-run/results; export SCORE_TRUTH=$SVH/cosigt-run/results; [ "$TEST" != cmrg-new ] || SCORE_TRUTH=$B/genotype-human/cosigt-run/results; }
[ "$PANEL" != cmrg-hprc ] || { R=$B/genotype-human/cosigt-run/results; PUB=${PUB:-$S0/resources/cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz}; }
[ "$PANEL" = "$COHORT" ] || [ $a = published ] || PUB=""
if [ $a = published ]; then d=$W/none; elif [[ $a = loc.* ]]; then d=$O/$k.calls; for s in $SAMPLES; do
  [ $(($(ls "$GT/$s"/loci/*/res.json.gz | wc -l) + $(failed "$GT/$s.log"))) -eq "$NR" ]; python3 -I "$S0/101-locityper-calls.py" "$GT/$s" "$s" "$d" "$v"; done
else d=$(ls -d "$SVO"/*/run/$t); [ "$(find "$d" -name "$f" | wc -l)" -eq "$n" ]; fi
ln -sfn "$P" "$W/partitions"; ln -sfn "$R" "$W/cosigt-run/results"; ln -sfn "$B/genotype-human/containers" "$W/containers"; ln -sfn "$d" "$W/fair/$l"
export FULL=1 FAIR=1 SCORE_W=$W SCORE_BED=$BED SCORE_PUB=$PUB FAIR_EXTRA=$X FULL_SAMPLES="$(echo $SAMPLES)"
taskset -c 64-127,192-255 nice -n 5 python3 -I "$S0/07-score.py" "$O/$k.score.tsv" "$T" "$@" 2> "$O/$k.score.log"
echo 0 > "$O/$k.done"
