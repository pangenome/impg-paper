#!/usr/bin/env bash
# SYNG with shorter syncmers on human regions (user 2026-12-26): syncmer length 41 and 31 against the default 63 (smer length 8 in all), 5 pilot people,
# 326 CMRG regions, 30X, impg 9d150ec as every human number. The calls with 63 are those of the 38-person run (91-full38.sh).
# 54-holdout-run.sh unchanged: the impg wrapper adds --syncmer-length to `impg syng`, and `impg map` and `impg genotype-infer` read the length from the index.
#   submit       octopus01: one Slurm job per length, 32 CPUs
#   task K       tux node: index per chromosome, then map and genotype-infer, calls to M/K/all/run/syng
#   score K      lambda01: 07-score.py on the 5 people (63 = calls of the 38-person run) -> M/K.score.tsv, then haplotypes with QV > 33
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); P="HG00438 HG00621 HG00673 HG00733 HG00735"; MP=/moosefs/guarracino/impg-paper; M=$MP/genotype-human-syng-length; L=/scratch/guarracino/tmp/impg-paper/holdout
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }; mkdir -p "$M/logs"
case $1 in
submit)
  mkdir -p "$M/scripts"; cp "$S0/54-holdout-run.sh" "$S0/113-syng-length.sh" "$M/scripts/"
  for x in 41:tux06 31:tux08; do sbatch --parsable -p tux -w "${x#*:}" -c 32 --mem 150G -t 24:00:00 -J "len.${x%:*}" -o "$M/logs/${x%:*}.log" --wrap "bash $M/scripts/113-syng-length.sh task ${x%:*}"; done;;
task)
  K=$2; N=$L/syng-length/$K; mkdir -p "$N"; [ "$(cat "$L/r38/impg.commit")" = 9d150eceb12466aadcfa43a4e135ab757fd69c43 ]
  printf '#!/bin/bash\n[ "$1" != syng ] || set -- "$@" --syncmer-length %s\nexec %s/r38/wrap/impg "$@"\n' "$K" "$L" > "$N/impg"; chmod +x "$N/impg"
  export RUN=$N/run IMPGB=$N/impg IMPGC=$L/r38/impg.commit SAMPLES_ONLY="$P"; cp=$(taskset -cp $$ | sed 's/.*: //'); log "start length $K on $(hostname -s), CPUs $cp"; df -h /scratch >&2
  for ph in graph sample; do bash "$M/scripts/54-holdout-run.sh" run syng "$cp" $ph; done
  du -sh "$N/run/syng" >&2; mkdir -p "$M/$K/all"; rsync -a --exclude 'panel.*' --exclude '*.gaf*' --exclude '*.fa' "$N/run" "$M/$K/all/"; log "end length $K";;
score)
  K=$2; B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp; W=$M/$K/score; d=$M/$K/all/run/syng; [ "$K" != 63 ] || d=$MP/genotype-human-full38/tux09/run/syng
  mkdir -p "$W/fair/score" "$W/cosigt-run"; for x in partitions cosigt-run/results containers; do ln -sfn "$B/genotype-human/$x" "$W/$x"; done; ln -sfn "$d" "$W/fair/x.syng"
  FULL=1 FAIR=1 SCORE_W=$W SCORE_BED=$S0/resources/cmrgs_refined.hprcy1.bed SCORE_PUB=$S0/resources/cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz FAIR_EXTRA=syng.x=syng:x.syng/default FULL_SAMPLES="$P" \
    taskset -c 64-127,192-255 nice python3 -I "$S0/07-score.py" "$M/$K.score.tsv" 24 2> "$M/$K.score.log"
  awk -F'\t' -v k="$K" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $c["method"] == "syng.x" && $c["status"] !~ /^truth_/ {n += 2; h += ($c["QV_1"] > 33) + ($c["QV_2"] > 33)} END {print "length " k ": " h " of " n " haplotypes with QV > 33"}' "$M/$K.score.tsv";;
*) log "unknown mode $1"; exit 1;;
esac
