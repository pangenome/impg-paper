#!/usr/bin/env bash
# Which signal makes Locityper 1.8.2 strong above 2X and weak below (user 2026-12-26)? Its score adds read alignments (weight 1 - skew) and read depth (weight 1 + skew), default --skew 0.85.
# The 38 people of cmrg-hprc, cmrg-5X, cmrg-2X and cmrg-1X, 326 regions, same BAMs, databases, seed and threads as 104-locityper-slurm.sh, only --skew changes: -0.999 = alignments, 0.999 = depth.
#   submit       octopus01: one Slurm array, 304 tasks (test, person, skew), 8 threads on 4 CPUs (measured: a task uses 2.9 CPUs at 1X and 3.7 at 30X)
#   task N       one task: preproc and genotype, res.json.gz of every region to OUT/TEST/SKEW/PERSON
#   score        lambda01: haplotypes with QV > 33 by test and skew (103-score-run.sh, two runs at a time, 24 threads each)
# The counts next to the default run: 121-locityper-signals.py (by region length), causes/locsig.py (against impg), causes/locwhy.py and causes/lockmer.py (which errors the read depth makes and repairs)
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); MP=/moosefs/guarracino/impg-paper; K=$MP/genotype-human-locityper; OUT=$MP/genotype-human-locityper-signals; V=1.8.2--hd612981_0
LC=/scratch/guarracino/tmp/impg-paper/cross; mkdir -p "$OUT/logs"; log() { echo "[$(date -Is)] $*" >&2; }
people() { sed 's|.*/||; s|\.final\.cram$||; s|^CT21796_\(NA24385\)_.*|\1|' "$S0/resources/1000G.hprcy1.txt"; }
list() { for k in -0.999 0.999; do for t in cmrg-1X cmrg-2X cmrg-5X cmrg-hprc; do for s in $(people); do echo "$t $s $k"; done; done; done; }
case $1 in
submit)
  [ "$(list | wc -l)" -eq 304 ]
  sbatch --parsable -p workers,tux -x octopus05 -t "${TL:-4:00:00}" -J loc-signals -a "${A:-1-304}%${NT:-40}" -c 4 --mem 16G -o "$OUT/logs/%a.log" --wrap "bash $S0/120-locityper-signals.sh task \$SLURM_ARRAY_TASK_ID";;
task)
  read -r t s k <<< "$(list | sed -n "$2p")"; T=8; G=$OUT/$t/$k; [ ! -s "$G/$s.done" ] || { log "$t $s $k done before"; exit 0; }
  D=$MP/genotype-human-new/$t; [ $t != cmrg-hprc ] || D=$K/$t; a=$D/reads/$s/realigned.bam; w=$LC/signals/$t.$s.$k; mkdir -p "$w" "$G" "$LC/ref"
  exec 9> "$LC/conf.lock"; flock 9; rsync -a "$MP/genotype-human-cross/ref/" "$K/GRCh38.primary.k25.jf" "$LC/ref/"; exec 9>&-
  R=$LC/ref/GRCh38.primary_assembly.genome.fa; J=$LC/ref/GRCh38.primary.k25.jf; B="-B /scratch -B /moosefs"; [ "$(readlink -f /scratch)" = /scratch ] || B="$B -B $(readlink -f /scratch)"
  I="singularity -s exec $B $K/containers/$V locityper"; log "start $t $s skew $k on $(hostname -s), $T threads"
  $I preproc -a "$a" -r "$R" -j "$J" -o "$w/pre" -@ "$T" > "$G/$s.preproc.log" 2>&1
  $I genotype -a "$a" -r "$R" -p "$w/pre" -d "$D/db.$V" -o "$w/gt" -s 1 --skew "$k" -@ "$T" > "$G/$s.log" 2>&1
  n=$(ls "$w"/gt/loci/*/res.json.gz | wc -l); f=$(sed 's/\x1b\[[0-9;]*m//g' "$G/$s.log" | grep -c "ERROR\] Error in locus" || [ $? = 1 ]); [ $((n + f)) -eq 326 ]
  rsync -a --prune-empty-dirs --include '*/' --include res.json.gz --exclude '*' "$w/gt/loci" "$G/$s/"; [ "$(ls "$G/$s"/loci/*/res.json.gz | wc -l)" -eq "$n" ]
  echo 0 > "$G/$s.done"; log "end $t $s skew $k: $n regions called, $f failed"; rm -r "$w";;
score)
  O=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/signals; mkdir -p "$O"; export S0 OUT O
  for t in cmrg-1X cmrg-2X cmrg-5X cmrg-hprc; do for k in -0.999 0.999; do [ "$(ls "$OUT/$t/$k"/*.done | wc -l)" -eq 38 ]; echo "$t $k"; done; done |
    xargs -P 2 -L 1 bash -c 'LOC_GT=$OUT/$1/$2 bash "$S0/103-score-run.sh" "$1" "loc.skew$2" "$O" 24 > "$O/$1.$2.log" 2>&1' _
  grep -H . "$O"/*.done;;
esac
