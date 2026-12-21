#!/usr/bin/env bash
# COSIGT SV benchmark (user 2026-12-21), tux side, as 91-full38.sh: COSIGT 4b345e6 and impg main 9d150ec (FastGA, wfmash, SYNG; defaults,
# --deterministic graphs, read GAF to genotype cos) on the 265 SV regions and the 64 HGSVCv3 samples, through 54-holdout-run.sh with
# HOLDOUT_L = LS, REGIONS_BED = the SV regions, no pilot samples (every sample reads its impg recruit output, 94-sv-reads.sh).
#   node      tux node: inputs of 93-sv-prep.sh and 94-sv-reads.sh from SV (/moosefs) to LS (local /scratch), the 9d150ec build (r464), the
#             wrappers and libraries of the holdout layout L, COSIGT's sandboxes and workflow scripts linked from L (tux06)
#   run TOOL CPUS  graph then sample phase, TOOL = cosigt | impgd | impgw | syng, 4 jobs x 8 threads
#   auto TOOL wait for SV/logs/recruit.all.done, then node, launch TOOL.a and TOOL.b, keep (unattended)
#   keep      calls, logs, steps (no graphs, GAFs, panels) to SV/out/HOST
#   score     07-score.py (SCORE_BED, SCORE_PUB = the SV regions and COSIGT's published SV calls at 30X) on a mirror LS/score/W -> SV/out/score
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; LS=/scratch/guarracino/tmp/impg-paper/sv; SV=/moosefs/guarracino/impg-paper/genotype-human-sv
M4=/moosefs/guarracino/impg-paper/genotype-human-rerun464; F=/scratch/guarracino/tmp/impg-paper/fair-tux; RS=$S0/resources/svs
SAMPLES=$(sed 's|.*/||; s|\.final\.cram$||; s|^CT21796_\(NA24385\)_.*|\1|' "$RS/1000G.hgsvcv3.txt"); [ "$(echo "$SAMPLES" | wc -l)" -eq 64 ]
case $1 in
node)
  mkdir -p "$LS/in/cosigt-run/results" "$LS/in/graph-ref" "$LS/wrap" "$LS/scripts"
  rsync -a "$S0/" "$LS/scripts/"; rsync -a "$M4/impg" "$M4/impg.commit" "$LS/"; [ "$(cat "$LS/impg.commit")" = 9d150eceb12466aadcfa43a4e135ab757fd69c43 ]
  echo "$SAMPLES" > "$LS/samples.txt"; ln -sfn "$L/lib" "$LS/lib"; ln -sfn "$L/bin" "$LS/bin"; ln -sfn "$L/in/cosigt_smk" "$LS/in/cosigt_smk"
  [ ! -d "$L/sandbox" ] || ln -sfn "$L/sandbox" "$LS/sandbox"
  rsync -a "$SV/partitions/" "$LS/in/partitions/"
  for d in minimap2 metadata impg bedtools; do rsync -a "$SV/cosigt-run/results/$d" "$LS/in/cosigt-run/results/"; done
  for c in $(ls "$LS/in/cosigt-run/results/minimap2"); do for x in "" .fai .gzi; do ln -sfn "$LS/in/cosigt-run/results/minimap2/$c/$c.fasta.gz$x" "$LS/in/graph-ref/$c.grch38.fa.gz$x"; done; done
  mkdir -p "$LS/in/recruit"; for s in $SAMPLES; do [ -s "$SV/recruit/$s.done" ] || { log "$s: reads not done"; exit 1; }
    [ -s "$LS/in/recruit/$s.done" ] || { rsync -a "$SV/recruit/$s" "$LS/in/recruit/"; [ "$(ls "$LS/in/recruit/$s" | wc -l)" -eq 530 ]; cp "$SV/recruit/$s.done" "$LS/in/recruit/"; }; done
  for w in bwa-mem2:bin/bwa-mem2.avx2 gfainject:bin/gfainject impg:impg/impg; do b=${w#*:}; d=$L; [ "${w%%:*}" = impg ] && d=$LS
    printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/%s "$@"\n' "$F" "$L" "$LS" "$d" "$b" > "$LS/wrap/${w%%:*}"; chmod +x "$LS/wrap/${w%%:*}"; done
  log "node $(hostname -s): $("$LS/wrap/impg" --version) $(cat "$LS/impg.commit"), $(ls "$LS"/in/recruit/*.done | wc -l) samples, $(ls "$LS"/in/partitions/*.fa.gz | wc -l) partitions, $(du -shL "$LS/in" | cut -f1)";;
run)
  export HOLDOUT_L=$LS REGIONS_BED=$RS/svs_refined.hgsvcv3.bed PILOT_SAMPLES="" RUN=$LS/run IMPGB=$LS/wrap/impg IMPGC=$LS/impg.commit COSGAF=1 SAMPLES_ONLY="$(echo $SAMPLES)"
  bash "$LS/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$LS/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
launch)
  # launch NAME TOOL CPUS: as 91-full38.sh launch (exit file, one load monitor per host, CPU% of processes outside LS)
  D=$LS/launch; mkdir -p "$D"; n=$2
  setsid nohup bash -c "bash '$S0/95-sv-run.sh' run $3 $4 > '$D/$n.log' 2>&1; echo \$? > '$D/$n.exit'" > /dev/null 2>&1 < /dev/null &
  log "$n started: pid $!, tool $3, cores $4"
  [ -s "$D/monitor.$(hostname -s).pid" ] && kill -0 "$(cat "$D/monitor.$(hostname -s).pid")" 2> /dev/null || {
    setsid nohup bash -c "while [ \$(ls '$D'/*.exit 2> /dev/null | wc -l) -lt \$(ls '$D'/*.log | grep -vc monitor) ]; do
      printf '%s\t%s\t%s\n' \"\$(date -Is)\" \"\$(cut -d' ' -f1-3 /proc/loadavg)\" \"\$(ps -eo pcpu,args --no-headers | awk '!/impg-paper\/sv\/|ps -eo|awk/ {s+=\$1} END {print s+0}')\" >> '$D/load.$(hostname -s).tsv'; sleep 60; done" > /dev/null 2>&1 < /dev/null &
    echo $! > "$D/monitor.$(hostname -s).pid"; }
  ;;
auto)
  # auto TOOL: wait for the recruit of the 64 samples on lambda01 (93-sv-prep.sh recruit), then node, launch of the 2 runners, keep
  while [ ! -s "$SV/logs/recruit.all.done" ]; do
    [ -s "$SV/logs/recruit.failed" ] && { log "recruit failed for: $(tr '\n' ' ' < "$SV/logs/recruit.failed")"; exit 1; }; sleep 600; done
  bash "$S0/95-sv-run.sh" node; bash "$LS/scripts/95-sv-run.sh" launch "$2.a" "$2" 24-39,72-87; bash "$LS/scripts/95-sv-run.sh" launch "$2.b" "$2" 0-15,48-63
  while [ ! -s "$LS/launch/$2.a.exit" ] || [ ! -s "$LS/launch/$2.b.exit" ]; do sleep 300; done
  log "$2: runner exits $(cat "$LS/launch/$2.a.exit") $(cat "$LS/launch/$2.b.exit")"; bash "$LS/scripts/95-sv-run.sh" keep
  [ "$(cat "$LS/launch/$2.a.exit" "$LS/launch/$2.b.exit" | tr -d '\n')" = 00 ];;
keep)
  mkdir -p "$SV/out/$(hostname -s)"; rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf' --exclude '*.gfa' --exclude '*.og' \
    --exclude 'pggb' --exclude '*.fasta.gz*' --exclude 'view' "$LS/run" "$LS/launch" "$SV/out/$(hostname -s)/"
  log "keep $(hostname -s): $(du -sh "$SV/out/$(hostname -s)" | cut -f1)";;
score)
  SW=$LS/score/W; B=$L/r461/score/bin; mkdir -p "$SW/fair/score"; ln -sfn "$LS/in/partitions" "$SW/partitions"; mkdir -p "$SW/cosigt-run"; ln -sfn "$LS/in/cosigt-run/results" "$SW/cosigt-run/results"
  for x in cosigt:cosigt impgd:sv.fastga impgw:sv.wfmash syng:sv.syng; do d=$(ls -d "$SV"/out/*/run/"${x%%:*}"); ln -sfn "$d" "$SW/fair/${x#*:}"; done
  export PATH=$B:$PATH; cd "$SW"
  SCORE_W=$SW SCORE_BED=$RS/svs_refined.hgsvcv3.bed SCORE_PUB=$RS/cosigt_locityper_svs_hgsvcv3_30X.tsv.gz FULL=1 FAIR=1 \
    FAIR_EXTRA="graph.sv.fastga=sv.fastga graph.sv.wfmash=sv.wfmash syng.sv=syng:sv.syng/default" FULL_SAMPLES="$(echo $SAMPLES)" \
    taskset -c 24-39,72-87 python3 -I "$LS/scripts/07-score.py" "$SW/fair/score/sv.score.tsv" 16 2> "$SW/fair/score/sv.score.log"
  tail -1 "$SW/fair/score/sv.score.log"; mkdir -p "$SV/out/score"; cp "$SW/fair/score/sv.score.tsv" "$SW/fair/score/sv.score.log" "$SV/out/score/";;
*) log "unknown mode $1"; exit 1;;
esac
