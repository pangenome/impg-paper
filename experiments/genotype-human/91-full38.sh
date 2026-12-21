#!/usr/bin/env bash
# Full CMRG benchmark (draft placeholder H6, user 2026-12-21): the 38 HPRCy1 samples at 30X, 326 CMRG regions, COSIGT 4b345e6,
# impg main 9d150ec (FastGA, wfmash, SYNG; defaults, --deterministic graphs, read GAF to genotype cos) as 89-rerun464.sh holdout.
# All 38 samples rerun from scratch in one run per tool (graph phase once, sample phase over the 38), so every tool's times cover the same work.
# Reads of the 23 samples not run before (positions 16-38 of resources/1000G.hprcy1.txt) as the holdout: 58-holdout-aws-cram.sh on lambda01.
#   reads CPUS NJ       lambda01: CRAM (AWS, md5 against the 1000 Genomes index), subset realignment, impg recruit for the 23 samples
#   clean [run]         lambda01: list (dry run) or delete the CRAMs of the 23 samples whose recruit is done
#   push                lambda01: recruit outputs of the 23 samples to M/in/recruit, the .done file last
#   node                tux node: 9d150ec binaries (r464 build) and wrapper to N = L/r38, reads of the 23 samples to L/in/recruit
#   run TOOL CPUS       tux node: 54-holdout-run.sh graph then sample phase on the 38 samples, TOOL = cosigt | impgd | impgw | syng
#   keep                tux node: calls, logs, steps (no graphs, GAFs, panels) to M/HOST
#   score               tux07: 07-score.py on a mirror of r461/score/W whose fair/ links point to this run -> M/score
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/r38; M=/moosefs/guarracino/impg-paper/genotype-human-full38
M4=/moosefs/guarracino/impg-paper/genotype-human-rerun464; MH=/moosefs/guarracino/impg-paper/genotype-human-holdout
H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/holdout
ALL=$(sed 's|.*/||; s|\.final\.cram$||' "$S0/resources/1000G.hprcy1.txt"); NEW=$(echo "$ALL" | tail -n +16)
[ "$(echo "$ALL" | wc -l)" -eq 38 ] && [ "$(echo "$NEW" | wc -l)" -eq 23 ]
case $1 in
reads)
  CPUS=$2; NJ=$3; mkdir -p "$H/logs"; : > "$H/logs/reads38.failed"
  log "reads: $(echo $NEW | wc -w) samples, $NJ at a time, 16 threads each, cores $CPUS"
  for s in $NEW; do [ -s "$H/recruit/$s.done" ] && log "$s: recruit done before, kept" || echo "$s"; done \
    | xargs -P "$NJ" -I{} bash -c 'bash "'"$H"'/scripts/58-holdout-aws-cram.sh" {} 16 "'"$CPUS"'" > "'"$H"'/logs/reads38.{}.log" 2>&1 || echo -e "{}\t$?" >> "'"$H"'/logs/reads38.failed"'
  n=$(wc -l < "$H/logs/reads38.failed"); log "reads: $n failed samples"; [ "$n" -eq 0 ];;
clean)
  C=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/download/cram
  for s in $NEW; do [ -s "$H/recruit/$s.done" ] || { log "$s: recruit not done, CRAM kept"; continue; }
    for f in "$C/$s.final.cram" "$C/$s.final.cram.crai"; do [ -e "$f" ] || continue
      if [ "${2:-}" = run ]; then rm "$f"; log "deleted $f"; else echo "would delete $f ($(stat -c %s "$f") bytes)"; fi; done; done;;
push)
  mkdir -p "$MH/in/recruit"
  for s in $NEW; do [ -s "$MH/in/recruit/$s.done" ] && continue; [ -s "$H/recruit/$s.done" ] || { log "$s: recruit not done"; exit 1; }
    rsync -a "$H/recruit/$s" "$MH/in/recruit/"; cp "$H/recruit/$s.log" "$H/recruit/$s.time" "$MH/in/recruit/"
    [ "$(ls "$MH/in/recruit/$s" | wc -l)" -eq 652 ] || { log "$s: $(ls "$MH/in/recruit/$s" | wc -l) files, expected 652"; exit 1; }
    cp "$H/recruit/$s.done" "$MH/in/recruit/"; log "pushed reads of $s"; done;;
node)
  mkdir -p "$N/wrap" "$N/scripts" "$L/in/recruit"; rsync -a "$M4/impg" "$M4/impg.commit" "$N/"; rsync -a "$S0/" "$N/scripts/"
  [ "$(cat "$N/impg.commit")" = 9d150eceb12466aadcfa43a4e135ab757fd69c43 ]
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/impg/impg "$@"\n' /scratch/guarracino/tmp/impg-paper/fair-tux "$L" "$N" "$N" > "$N/wrap/impg"; chmod +x "$N/wrap/impg"
  for s in $NEW; do [ -s "$L/in/recruit/$s.done" ] && continue; [ -s "$MH/in/recruit/$s.done" ] || { log "$s: reads not pushed"; exit 1; }
    rsync -a "$MH/in/recruit/$s" "$L/in/recruit/"; [ "$(ls "$L/in/recruit/$s" | wc -l)" -eq 652 ]; cp "$MH/in/recruit/$s.done" "$L/in/recruit/"; done
  log "node $(hostname -s): $("$N/wrap/impg" --version) $(cat "$N/impg.commit"), md5 $(md5sum < "$N/impg/impg" | cut -c1-8), $(ls "$L"/in/recruit/*.done | wc -l) recruit samples";;
run)
  for s in $NEW; do [ -s "$L/in/recruit/$s.done" ] || { log "$s: no reads on $(hostname -s)"; exit 1; }; done
  export RUN=$N/run IMPGB=$N/wrap/impg IMPGC=$N/impg.commit COSGAF=1 SAMPLES_ONLY="$(echo $ALL)"
  bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
launch)
  # launch NAME TOOL CPUS: run detached with an exit file; one load monitor per host (loadavg and CPU% of processes outside N, every 60 s)
  # until every launched run of the host has its exit file
  D=$N/launch; mkdir -p "$D"; n=$2
  setsid nohup bash -c "bash '$S0/91-full38.sh' run $3 $4 > '$D/$n.log' 2>&1; echo \$? > '$D/$n.exit'" > /dev/null 2>&1 < /dev/null &
  log "$n started: pid $!, tool $3, cores $4"
  [ -s "$D/monitor.$(hostname -s).pid" ] && kill -0 "$(cat "$D/monitor.$(hostname -s).pid")" 2> /dev/null || {
    setsid nohup bash -c "while [ \$(ls '$D'/*.exit 2> /dev/null | wc -l) -lt \$(ls '$D'/*.log | grep -vc monitor) ]; do
      printf '%s\t%s\t%s\n' \"\$(date -Is)\" \"\$(cut -d' ' -f1-3 /proc/loadavg)\" \"\$(ps -eo pcpu,args --no-headers | awk '!/r38|ps -eo|awk/ {s+=\$1} END {print s+0}')\" >> '$D/load.$(hostname -s).tsv'; sleep 60; done" > /dev/null 2>&1 < /dev/null &
    echo $! > "$D/monitor.$(hostname -s).pid"; }
  ;;
keep)
  mkdir -p "$M/$(hostname -s)"; rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf' --exclude '*.gfa' --exclude '*.og' \
    --exclude 'pggb' --exclude '*.fasta.gz*' --exclude 'view' "$N/run" "$N/launch" "$M/$(hostname -s)/"
  for t in impgd impgw; do [ -d "$N/run/$t" ] || continue; (cd "$N/run/$t"; for r in */; do [ -s "$r/g.gfa" ] && md5sum "$r/g.gfa"; done) > "$M/$(hostname -s)/$t.gfa.md5"; done
  log "keep $(hostname -s): $(du -sh "$M/$(hostname -s)" | cut -f1)";;
score)
  # mirror of r461/score/W (partitions, cosigt-run sequences) with its own fair/ links, so earlier score links stay as they are
  SW=$N/score/W; B=$L/r461/score/bin; mkdir -p "$SW/fair/score"
  ln -sfn "$L/r461/score/W/partitions" "$SW/partitions"; ln -sfn "$L/r461/score/W/cosigt-run" "$SW/cosigt-run"
  for x in cosigt:cosigt impgd:r38.fastga impgw:r38.wfmash syng:r38.syng; do d=$(ls -d "$M"/*/run/"${x%%:*}"); ln -sfn "$d" "$SW/fair/${x#*:}"; done
  X="graph.r38.fastga=r38.fastga graph.r38.wfmash=r38.wfmash syng.r38=syng:r38.syng/default"
  export PATH=$B:$PATH; cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$(echo $ALL)" taskset -c 24-39,72-87 python3 -I "$N/scripts/07-score.py" "$SW/fair/score/r38.score.tsv" 16 2> "$SW/fair/score/r38.score.log"
  tail -1 "$SW/fair/score/r38.score.log"; mkdir -p "$M/score"; cp "$SW/fair/score/r38.score.tsv" "$SW/fair/score/r38.score.log" "$M/score/";;
*) log "unknown mode $1"; exit 1;;
esac
