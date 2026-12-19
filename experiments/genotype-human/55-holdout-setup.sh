#!/usr/bin/env bash
# Holdout of the FastGA filter (user 2026-12-18): inputs of 54-holdout-run.sh.
#   push        lambda01: copy each finished impg recruit output (53-holdout-reads.sh) to M/in/recruit, the .done file last; loops until all samples are copied
#   node [cosigt]  tux node: copy M (impg 32933b8 binaries, libraries, scripts, region inputs; COSIGT sandboxes only with "cosigt", from sandbox-tar) to local
#               /scratch L, link the read-only inputs of the pilot tux runs (fair-tux: partitions, minimap2 PAFs and GRCh38 chromosomes, pilot
#               recruited reads, Ubuntu 24.04 sandbox), write the wrappers
#   pull        tux node: copy M/in/recruit to L/in/recruit, the .done files last; loops until all samples are there
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
M=/moosefs/guarracino/impg-paper/genotype-human-holdout; L=/scratch/guarracino/tmp/impg-paper/holdout; F=/scratch/guarracino/tmp/impg-paper/fair-tux
H=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/holdout
case $1 in
push)
  mkdir -p "$M/in/recruit"
  while true; do
    n=0
    for s in $(cat "$H/samples.txt"); do
      [ -s "$M/in/recruit/$s.done" ] && { n=$((n + 1)); continue; }
      [ -s "$H/recruit/$s.done" ] || continue
      rsync -a "$H/recruit/$s" "$M/in/recruit/"; cp "$H/recruit/$s.log" "$H/recruit/$s.time" "$M/in/recruit/"
      [ "$(ls "$M/in/recruit/$s" | wc -l)" -eq 652 ] || { log "$s: $(ls "$M/in/recruit/$s" | wc -l) files copied, expected 652"; exit 1; }
      cp "$H/recruit/$s.done" "$M/in/recruit/"; log "pushed reads of $s"; n=$((n + 1))
    done
    [ "$n" -lt "$(wc -w < "$H/samples.txt")" ] || break
    sleep 120
  done
  log "push: all $n samples copied";;
node)
  mkdir -p "$L/in/cosigt-run/results" "$L/run/logs" "$L/wrap" "$L/in/graph-ref"
  rsync -a "$M/impg" "$M/lib" "$M/bin" "$M/scripts" "$M/impg.commit" "$M/samples.txt" "$L/"
  rsync -a --exclude recruit "$M/in/" "$L/in/"
  # COSIGT sandboxes (apptainer build --sandbox of COSIGT's images on lambda01), one tar each on /moosefs (many small files copy slowly)
  [ "${2:-}" != cosigt ] || { mkdir -p "$L/sandbox"; [ -s "$M/sandbox-tar/done" ]; for f in "$M"/sandbox-tar/*.tar; do tar -C "$L/sandbox" -xf "$f"; done
    for d in "$L"/sandbox/*/; do mkdir -p "$d/scratch"; done; log "$(ls -d "$L"/sandbox/*/ | wc -l) COSIGT sandboxes"; }
  ln -sfn "$F/in/partitions" "$L/in/partitions"
  for d in minimap2 samtools kfilt; do ln -sfn "$F/in/cosigt-run/results/$d" "$L/in/cosigt-run/results/$d"; done
  for c in $(ls "$L/in/cosigt-run/results/minimap2"); do for x in "" .fai .gzi; do ln -sfn "$L/in/cosigt-run/results/minimap2/$c/$c.fasta.gz$x" "$L/in/graph-ref/$c.grch38.fa.gz$x"; done; done
  for n in impg:impg/impg bwa-mem2:bin/bwa-mem2.avx2 gfainject:bin/gfainject; do w=${n%%:*}; b=${n#*:}
    printf '#!/bin/bash\n# lambda01 binary (Ubuntu 24.04 build) in the Ubuntu 24.04 sandbox of the pilot tux runs\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/%s "$@"\n' "$F" "$L" "$L" "$L" "$b" > "$L/wrap/$w"; chmod +x "$L/wrap/$w"; done
  log "node $(hostname -s): impg $("$L/wrap/impg" --version) $(cat "$L/impg.commit"), md5 $(md5sum < "$L/impg/impg" | cut -c1-8), $("$L/wrap/gfainject" --version), $(ls "$L/in/partitions" | wc -l) partition files, $(du -shL "$L" | cut -f1)";;
pull)
  mkdir -p "$L/in/recruit"
  while true; do
    rsync -a --exclude '*.done' "$M/in/recruit/" "$L/in/recruit/"
    for f in "$M"/in/recruit/*.done; do [ -e "$f" ] || continue; s=$(basename "$f" .done)
      [ -s "$L/in/recruit/$s.done" ] || { [ "$(ls "$L/in/recruit/$s" | wc -l)" -eq 652 ] && cp "$f" "$L/in/recruit/" && log "pulled reads of $s"; }; done
    [ "$(ls "$L"/in/recruit/*.done 2> /dev/null | wc -l)" -lt "$(wc -w < "$L/samples.txt")" ] || break
    sleep 120
  done
  log "pull: all samples on $(hostname -s)";;
*) log "unknown mode $1"; exit 1;;
esac
