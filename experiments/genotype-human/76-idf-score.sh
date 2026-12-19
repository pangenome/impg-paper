#!/usr/bin/env bash
# SIFT IDF node weight (75-idf-run.sh): collect the calls and score them as 56-holdout-score.sh.
#   collect TOOL   on the node of TOOL: steps tables, logs, per region and variant the done and cos files, to M/run/TOOL.VARIANT
#   score SET      on tux06, SET = pilot (the 5 pilot samples, the only set we choose a variant on) or holdout (the 10 holdout samples):
#                  07-score.py FULL=1 FAIR=1 on a mirror where fair/TOOL.VARIANT holds the calls, methods graph.idf.TOOL.VARIANT
#                  (the fixed methods of 07-score.py find no calls there and give NO_CALL rows, which 77-idf-tables.py drops)
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
M=/moosefs/guarracino/impg-paper/genotype-human-idf; L=/scratch/guarracino/tmp/impg-paper/holdout; VARIANTS="none idf sqrt-idf idf.nomask"
case $1 in
collect)
  t=$2; mkdir -p "$M/run/steps" "$M/run/logs"
  rsync -a "$L/idf/steps/" "$M/run/steps/"; rsync -a "$L/idf/logs/" "$M/run/logs/"
  for v in $VARIANTS; do
    mkdir -p "$M/run/$t.$v"
    for d in "$L/idf/$t"/*/; do r=$(basename "$d"); mkdir -p "$M/run/$t.$v/$r"; cp "$d/$v/done" "$d/$v"/*.cos.tsv "$d/$v"/*.cos.log "$M/run/$t.$v/$r/"; done
  done
  cat "$L"/idf/$t/*/baseline_check.tsv > "$M/run/$t.baseline_check.tsv"
  log "collect $t from $(hostname -s): $(ls "$M"/run/$t.none/*/done | wc -l) regions, baseline check (exit of cmp, 0 = same call rows as the holdout): $(cut -f3 "$M/run/$t.baseline_check.tsv" | sort | uniq -c | tr '\n' ' ')";;
score)
  set_=$2; SW=/scratch/guarracino/tmp/impg-paper/idf-score/W; S=/scratch/guarracino/tmp/impg-paper/score-tux; F=/scratch/guarracino/tmp/impg-paper/fair-tux
  case $set_ in pilot) SS="HG00438 HG00621 HG00673 HG00733 HG00735";; holdout) SS=$(cat "$L/samples.txt");; *) log "unknown set $set_"; exit 1;; esac
  mkdir -p "$SW/fair/score/tmp" "$SW/cosigt-run/results/bedtools" "$SW/../bin"
  rsync -a "$L/in/cosigt-run/results/impg" "$SW/cosigt-run/results/"; rsync -a "$L/in/cosigt-run/results/bedtools/getfasta" "$SW/cosigt-run/results/bedtools/"
  ln -sfn "$F/in/cosigt-run/results/minimap2" "$SW/cosigt-run/results/minimap2"; ln -sfn "$F/in/partitions" "$SW/partitions"
  X=""; for t in impgd impgw; do for v in $VARIANTS; do rsync -a "$M/run/$t.$v" "$SW/fair/"; X="$X graph.idf.$t.$v=$t.$v"; done; done
  U=$F/ubuntu2404; B=$SW/../bin; [ -x "$S/cbin/compute_qv" ] && [ -x "$S/bin/samtools.bin" ]
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s %s/bin/samtools.bin "$@"\n' "$U" "$S" > "$B/samtools"
  printf '#!/bin/bash\n# apptainer exec -B DIR IMAGE CMD...: CMD in the Ubuntu sandbox with compute_qv on PATH, /scratch bound\n[ "$1 $2" = "exec -B" ] || { echo "apptainer wrapper: unexpected $*" >&2; exit 2; }\nexec singularity -s exec -B /scratch %s env PATH=%s/cbin:/usr/bin:/bin "${@:5}"\n' "$U" "$S" > "$B/apptainer"
  chmod +x "$B/samtools" "$B/apptainer"; export PATH=$B:$PATH
  samtools --version | head -1; apptainer exec -B "$SW" x bash -c 'command -v compute_qv'
  cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$SS" \
    taskset -c 24-39,72-87 python3 -I "$L/scripts/07-score.py" "$SW/fair/score/idf.$set_.score.tsv" 16 2> "$SW/fair/score/idf.$set_.score.log"
  tail -1 "$SW/fair/score/idf.$set_.score.log"; mkdir -p "$M/score"; cp "$SW/fair/score/idf.$set_.score.tsv" "$SW/fair/score/idf.$set_.score.log" "$M/score/";;
*) log "unknown mode $1"; exit 1;;
esac
