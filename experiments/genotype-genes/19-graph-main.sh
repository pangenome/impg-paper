#!/usr/bin/env bash
# Third path, genotyping steps only, with an impg build that has #421 (--target-path takes a P-line name with ':start-end'
# and scores every candidate on its whole path) and #422 (impg project --weight-queries, as gafpack --weight-queries):
# impg project --graph-contribution-model length-normalized --weight-queries, then impg genotype cos --graph with the
# same model and --target-path <S288C#0 P-line>, the settings closest to COSIGT's gafpack --len-scale --weight-queries.
# Reuses the region graphs and GAFs of graph_region.sh (impg d98a430): no query, read recruitment or alignment is rerun.
# Outputs <sample>.proj_wq and <sample>.cos_wq.tsv per region; steps timed into steps_wq.tsv; writes graph/<SET>.wq.done.
# Usage: 19-graph-main.sh SET IMPG CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; BIN=$2; N=$(taskset -c "$3" nproc); export BIN SAMPLES
log "start genotype steps (weight-queries, target path) $SET: $BIN ($("$BIN" --version)), $(wc -l < "$W/regions/$SET.refined.bed") regions, $N lanes"
cut -f1-3 "$W/regions/$SET.refined.bed" | taskset -c "$3" xargs -P "$N" -L 1 bash -c '
  set -euo pipefail; d='"$W"'/graph/'"$SET"'/$0_$1_$2; cd "$d"; [ -f done ]
  ref=$(grep -o "^>S288C#0#$0:[0-9]*-[0-9]*" paths.fa | head -1 | cut -c2-); [ -n "$ref" ] || { echo "$d: no S288C#0 path" >&2; exit 1; }
  : > steps_wq.tsv
  for s in $SAMPLES; do
    if [ ! -s $s.gaf ]; then : > $s.cos_wq.tsv; echo "$d $s: 0 GAF records, NO_CALL" >&2; continue; fi
    for st in project_wq cos_wq; do
      case $st in
        project_wq) rm -rf $s.proj_wq; cmd=("$BIN" project --gfa g.gfa --gaf $s.gaf -O $s.proj_wq --graph-contribution-model length-normalized --weight-queries -t 1); out=$s.project_wq.log;;
        cos_wq) cmd=("$BIN" genotype cos --graph g.gfa --proj $s.proj_wq --target-path "$ref" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t 1); out=$s.cos_wq.tsv;;
      esac
      /usr/bin/time -f "%e\t%M" -o t.$s.$st "${cmd[@]}" > $out 2> $s.$st.wq.log
      printf "%s\t%s\t0\t%s\n" "$d" "$s.$st" "$(tail -1 t.$s.$st)" >> steps_wq.tsv; rm t.$s.$st
    done
  done'
echo 0 > "$W/graph/$SET.wq.done"
log "end genotype steps $SET: $(ls "$W"/graph/$SET/*/steps_wq.tsv | wc -l) regions"
