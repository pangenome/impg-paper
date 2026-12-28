#!/usr/bin/env bash
# Graph features of the study "impg genotype above 2X": node coverage, edge counts and read alignments of every person and region (described in feat/README.md).
# Same alignments as 54-holdout-run.sh and 105-new-people.sh: bwa-mem2 -p -h 10000 -c 500 on the paths of the stored graph, gfainject --alt-hits 10000, same binaries and libraries.
# One thread per sample with -K 80000000, the batch of the -t 8 of those runs. features.py compares every node pack with the stored one.
#   soft                         tux09, once: binaries and their libraries, and the reads of the 5 people that only tux09 has, to RUN
#   submit QUEUE WORKERS CPUS GB [sbatch options]   octopus01: a Slurm array of equal workers for the parts in queue.QUEUE
#   work QUEUE                   takes the lines INPUT PANEL PART PARTS of queue.QUEUE in their order, each part once (RUN/claim), log and exit code of each part in RUN/logs and RUN/done. RUN/done/INPUT.TEST.npz.done and .proof.done: all regions of a test are ready, and its proof has run. INPUT = impgd (FastGA) or impgw (wfmash), PANEL = cmrg-hprc cmrg-hgsvc sv-hprc sv-hgsvc, a part has every PARTS-th region
#   job INPUT PANEL PART PARTS   prep of every region, map of every person and region, features.py as soon as a region and test is complete, proof.py and readcheck.py for the tests that are complete at the end
#   prep, map                    one region, one person and region (called by job)
set -euo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; M=/moosefs/guarracino/impg-paper; RUN=$G/feat/graph-run; L=/scratch/guarracino/tmp/impg-paper; W=$L/above2x/graph
S=$G/feat/graph-run/scripts; PY=$G/env/bin/python; mode=$1; log() { echo "[$(date '+%F %T %Z')] $*"; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
bin() { local b=$1; shift; "$W/soft/ld-linux-x86-64.so.2" --library-path "$W/soft/lib" "$W/soft/$b" "$@"; }   # the libraries of the container of the stored runs
if [ "$mode" = job ] || [ "$mode" = prep ] || [ "$mode" = map ]; then a=$2; p=$3; part=$4; D=$W/$a.$p.$part
  case $p in cmrg-hprc) GR=$M/genotype-human-new/cmrg-hprc/graphs T="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X";; cmrg-hgsvc) GR=$M/genotype-human-new/cmrg-new/graphs T="cmrg-hgsvc cmrg-new";;
    sv-hprc) GR=$M/genotype-human-new/sv-new/graphs T="sv-hprc sv-new";; sv-hgsvc) GR=$M/genotype-human-sv/graphs T="sv-hgsvc";; esac; fi
reads() { case $1 in cmrg-hprc) echo $RUN/reads.cmrg-hprc;; cmrg-hgsvc|sv-hprc) echo $M/genotype-human-cross/$1/recruit;; sv-hgsvc) echo $M/genotype-human-sv/recruit;; *) echo $M/genotype-human-new/$1/recruit;; esac; }
case $mode in
soft)
  B=$L/fair-tux/ubuntu2404; H=$L/holdout; mkdir -p "$RUN/soft/lib" "$RUN/reads.cmrg-hprc"; cp -L "$B/lib64/ld-linux-x86-64.so.2" "$H/bin/bwa-mem2.avx2" "$H/bin/gfainject" "$RUN/soft/"
  for x in libpthread.so.0 libm.so.6 libz.so.1 libstdc++.so.6 libgcc_s.so.1 libc.so.6 libdl.so.2; do cp -L "$B/lib/x86_64-linux-gnu/$x" "$RUN/soft/lib/"; done
  g++ -O3 -march=x86-64-v3 -std=c++17 -static -Wall -Wextra -o "$RUN/soft/gaf2feat" "$S/gaf2feat.cpp"; (cd "$RUN/soft"; md5sum bwa-mem2.avx2 gfainject gaf2feat)
  for s in "$M"/genotype-human-holdout/in/recruit/*.done; do s=$(basename "$s" .done); ln -sfn "$M/genotype-human-holdout/in/recruit/$s" "$RUN/reads.cmrg-hprc/$s"; done
  for s in HG00438 HG00621 HG00673 HG00733 HG00735; do o=$RUN/reads.cmrg-hprc/$s; mkdir -p "$o"; R=$H/in/cosigt-run/results
    for f in "$R/samtools/fasta/$s"/chr*/chr*_*_*/*.mapped.fasta.gz "$R/kfilt/$s"/chr*/chr*_*_*/*.unmapped.fasta.gz; do echo "$f $o/$(basename "$f" .fasta.gz).fa.gz"; done; done | xargs -P 16 -L 1 cp
  for s in "$RUN"/reads.cmrg-hprc/*; do echo "$(basename "$s") $(ls "$s"/ | wc -l)"; done; echo 0 > "$RUN/soft.done"; log "soft end";;
submit)
  q=$2; mkdir -p "$RUN/logs"; sbatch --parsable -D /tmp -c "$4" --mem "${5}G" -t 5-00:00:00 -J "above2x.graph.$q" -a "1-$3" -o "$RUN/logs/work.$q.%A.%a.log" "${@:6}" --wrap "bash $S/feat-graph.sh work $q";;
work)
  mkdir -p "$RUN/claim" "$RUN/logs" "$RUN/done"
  while read -r i p k n; do mkdir "$RUN/claim/$i.$p.$k" 2> /dev/null || continue
    log "$i $p part $k of $n starts"; e=0; bash "$S/feat-graph.sh" job $i $p $k $n > "$RUN/logs/$i.$p.$k.log" 2>&1 < /dev/null || e=$?; echo $e > "$RUN/done/$i.$p.$k.done"; log "$i $p part $k of $n ends with $e"; done < "$S/queue.$2";;
job)
  n=$SLURM_CPUS_PER_TASK; mkdir -p "$W"; rm -rf "$D"; mkdir "$D"; exec 9> "$W/soft.lock"; flock 9; rsync -a "$RUN/soft/" "$W/soft/"; exec 9>&-
  log "start $a $p part $part of $5 on $(hostname -s), $n processes, $(df -h /scratch | tail -1 | awk '{print $4}') free on /scratch"
  $PY "$S/features.py" list $a $p $part $5 ${ONLY:-} > "$D.tasks"; log "$(wc -l < "$D.tasks") sample-regions: $(cut -d' ' -f1 "$D.tasks" | sort | uniq -c | tr '\n' ' ')"
  cut -d' ' -f2 "$D.tasks" | awk '!s[$0]++' | xargs -P "$n" -I{} bash "$S/feat-graph.sh" prep $a $p $part {}; log "graphs and indexes ready: $(du -sh "$D" | cut -f1)"
  xargs -P "$n" -L 1 bash "$S/feat-graph.sh" map $a $p $part < "$D.tasks" || { log "FAILED"; exit 1; }
  rm -r "$D" "$D.tasks"; log "maps end"
  for t in $T; do k=$($PY -c "import sys; sys.path.insert(0, '$G/scripts'); import harness; print(len(harness.regions('$t')))"); m=$(ls "$G/feat/$a/$t" | grep -c '[0-9]\.npz$'); log "$a $t: $m of $k regions"
    [ "$m" -lt "$k" ] || { $PY "$S/proof.py" $a "$n" $t | tee "$RUN/proof/$a.$t.tsv"; $PY "$S/readcheck.py" $a "$((n / 2))" $t | tee "$RUN/proof/$a.$t.readcheck.tsv"; echo 0 > "$RUN/done/$a.$t.proof.done"; }; done; log "end $a $p part $part";;
prep)
  r=$5; d=$D/$r; mkdir -p "$d"; cp "$GR/$a/$r/g.gfa" "$d/"
  if [ -s "$GR/$a/$r/paths.fa" ]; then cp "$GR/$a/$r/paths.fa" "$d/"; else $PY -I "$S/gfa_paths.py" "$d/g.gfa" > "$d/paths.fa" 2> "$d/paths.log"; fi
  bin bwa-mem2.avx2 index -p "$d/paths.fa" "$d/paths.fa" > "$d/index.log" 2>&1;;
map)
  [ "$5" != work ] || exec bash "$S/feat-graph.sh" work "$6"   # a last line "work QUEUE" in the task list keeps the processors of a job for the next parts
  t=$5; r=$6; s=$7; d=$D/$r; o=$d/$t; [ ! -s "$G/feat/$a/$t/$r.npz" ] || exit 0; mkdir -p "$o"; x=/dev/shm/above2x.$a.$t.$r.$s.sam; trap 'rm -f "$x"' EXIT; q=$(reads $t)/$s/$r; t0=$(date +%s.%N)
  zcat "$q.mapped.fa.gz" "$q.unmapped.fa.gz" | bin bwa-mem2.avx2 mem -t 1 -K 80000000 -p -h 10000 -c 500 "$d/paths.fa" /dev/stdin > "$x" 2> "$o/$s.bwa.log"; t1=$(date +%s.%N)
  bin gfainject --gfa "$d/g.gfa" --sam "$x" --alt-hits 10000 | "$W/soft/gaf2feat" "$d/g.gfa" "$x" "$s" "$o/$s.feat.tsv" | gzip -4 > "$o/$s.reads.gz"; t2=$(date +%s.%N)
  echo 0 > "$o/$s.ok"; log "map $t $r $s: $(awk -v a=$t0 -v b=$t1 -v c=$t2 'BEGIN {printf "bwa-mem2 %.1f s, projection and counts %.1f s", b - a, c - b}') $(awk '$1 == "S" {printf ", %s %s", $2, $3}' "$o/$s.feat.tsv")"
  n=$(grep -c "^$t $r " "$D.tasks"); if [ "$(ls "$o" | grep -c '\.ok$')" -eq "$n" ] && mkdir "$o/claim" 2> /dev/null; then $PY "$S/features.py" join $a $p $t $r "$o"; rm -r "$o"
    [ "$(ls "$G/feat/$a/$t" | grep -c '[0-9]\.npz$')" -lt "$(case $t in cmrg*) echo 326;; *) echo 265;; esac)" ] || echo 0 > "$RUN/done/$a.$t.npz.done"; fi;;
*) echo "unknown mode $mode" >&2; exit 1;;
esac
