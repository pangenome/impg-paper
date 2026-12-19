#!/usr/bin/env bash
# Holdout of the FastGA filter (user 2026-12-18): collect the 54-holdout-run.sh outputs and score them like the fair run.
#   collect TOOL   on the tux node of TOOL: steps tables, logs, and per region the call files, graph.done/done, query.log, check.tsv
#                  (graphs and alignments stay on the node) to M/run
#   score          on tux06: 07-score.py (FULL=1 FAIR=1) on a mirror (SCORE_W) where fair/TOOL holds the holdout outputs, so that
#                  cosigt.fair = holdout COSIGT, graph.det = impgd (FastGA default), graph.wfmash = impgw, and FAIR_EXTRA adds
#                  graph.fastga.mml1k = impgfm1k and graph.fastga.mml1k.k101 = impgfmk. compute_qv and samtools as in 48-score-tux.sh
#                  (binaries unpacked from the COSIGT containers, run in the Ubuntu 24.04 sandbox). Samples: the 5 pilot and 10 holdout samples.
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
M=/moosefs/guarracino/impg-paper/genotype-human-holdout; L=/scratch/guarracino/tmp/impg-paper/holdout
case $1 in
collect)
  t=$2; mkdir -p "$M/run/$t" "$M/run/steps" "$M/run/logs"
  rsync -a "$L/run/steps/" "$M/run/steps/"; rsync -a "$L/run/logs/" "$M/run/logs/"
  rsync -a --include '*/' --include 'done' --include 'graph.done' --include '*.cos.tsv' --include '*.cos.log' --include 'query.log' --include 'check.tsv' \
    --include '*.cosigt_genotype.tsv' --include '*.fasta.gz.fai' --exclude '*' "$L/run/$t/" "$M/run/$t/"
  log "collect $t from $(hostname -s): $(ls "$M"/run/$t/*/done | wc -l) done jobs, $(ls "$M"/run/steps/$t.*.tsv | wc -l) steps tables";;
score)
  SW=/scratch/guarracino/tmp/impg-paper/holdout-score/W; S=/scratch/guarracino/tmp/impg-paper/score-tux; F=/scratch/guarracino/tmp/impg-paper/fair-tux
  mkdir -p "$SW/fair/score/tmp" "$SW/cosigt-run/results/bedtools" "$SW/../bin"
  rsync -a "$L/in/cosigt-run/results/impg" "$SW/cosigt-run/results/"; rsync -a "$L/in/cosigt-run/results/bedtools/getfasta" "$SW/cosigt-run/results/bedtools/"
  ln -sfn "$F/in/cosigt-run/results/minimap2" "$SW/cosigt-run/results/minimap2"; ln -sfn "$F/in/partitions" "$SW/partitions"
  for t in cosigt impgd impgfm1k impgfmk impgw; do rsync -a "$M/run/$t" "$SW/fair/"; done
  U=$F/ubuntu2404; B=$SW/../bin; [ -x "$S/cbin/compute_qv" ] && [ -x "$S/bin/samtools.bin" ]
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s %s/bin/samtools.bin "$@"\n' "$U" "$S" > "$B/samtools"
  printf '#!/bin/bash\n# apptainer exec -B DIR IMAGE CMD...: CMD in the Ubuntu sandbox with compute_qv on PATH, /scratch bound\n[ "$1 $2" = "exec -B" ] || { echo "apptainer wrapper: unexpected $*" >&2; exit 2; }\nexec singularity -s exec -B /scratch %s env PATH=%s/cbin:/usr/bin:/bin "${@:5}"\n' "$U" "$S" > "$B/apptainer"
  chmod +x "$B/samtools" "$B/apptainer"; export PATH=$B:$PATH
  samtools --version | head -1; apptainer exec -B "$SW" x bash -c 'command -v compute_qv'
  cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="graph.fastga.mml1k=impgfm1k graph.fastga.mml1k.k101=impgfmk" FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735 $(cat "$L/samples.txt")" \
    taskset -c 24-39,72-87 python3 -I "$L/scripts/07-score.py" "$SW/fair/score/holdout.score.tsv" 16 2> "$SW/fair/score/holdout.score.log"
  tail -1 "$SW/fair/score/holdout.score.log"; mkdir -p "$M/score"; cp "$SW/fair/score/holdout.score.tsv" "$SW/fair/score/holdout.score.log" "$M/score/";;
*) log "unknown mode $1"; exit 1;;
esac
