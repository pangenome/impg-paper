#!/usr/bin/env bash
# Third path, genotype cos on the whole region graph, as COSIGT genotypes its whole region graph.
# graph_region.sh passed --target-path <S288C#0 path>:0-<length>, and impg (58263f5, collect_graph_candidates) then cuts
# every candidate path to the same offsets 0-<length>, so paths longer than S288C#0's lose their tail (reported to the
# coordinator; the path name alone is refused because it contains ':start-end'). Without --target-path every path is a
# candidate over its whole length. Two contribution models: raw (impg default, <sample>.cos_whole.tsv) and
# length-normalized (closest impg setting to COSIGT's `gafpack --len-scale`, <sample>.cos_ln.tsv, after impg project
# with the same model). COSIGT's other gafpack option, --weight-queries (a read with n alignments adds 1/n to each), has
# no impg counterpart. Reuses the GFA, GAF and raw projection of graph_region.sh.
# Steps are timed into steps_ln.tsv per region. Writes graph/<SET>.ln.done.
# Usage: 16-graph-lennorm.sh SET IMPG CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; BIN=$2; N=$(taskset -c "$3" nproc); export BIN SAMPLES
log "start whole-graph genotype cos (raw, length-normalized) $SET: $(wc -l < "$W/regions/$SET.refined.bed") regions, $N lanes"
cut -f1-3 "$W/regions/$SET.refined.bed" | taskset -c "$3" xargs -P "$N" -L 1 bash -c '
  set -euo pipefail; d='"$W"'/graph/'"$SET"'/$0_$1_$2; cd "$d"; [ -f done ]
  : > steps_ln.tsv
  for s in $SAMPLES; do
    if [ ! -s $s.gaf ]; then : > $s.cos_whole.tsv; : > $s.cos_ln.tsv; echo "$d $s: 0 GAF records, NO_CALL" >&2; continue; fi
    for st in cos_whole project_ln cos_ln; do
      case $st in
        cos_whole) cmd=("$BIN" genotype cos --graph g.gfa --proj $s.proj --ploidy 2 --top-n 1 -t 1); out=$s.cos_whole.tsv;;
        project_ln) rm -rf $s.proj_ln; cmd=("$BIN" project --gfa g.gfa --gaf $s.gaf -O $s.proj_ln --graph-contribution-model length-normalized -t 1); out=$s.project_ln.log;;
        cos_ln) cmd=("$BIN" genotype cos --graph g.gfa --proj $s.proj_ln --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t 1); out=$s.cos_ln.tsv;;
      esac
      /usr/bin/time -f "%e\t%M" -o t.$s.$st "${cmd[@]}" > $out 2> $s.$st.ln.log
      printf "%s\t%s\t0\t%s\n" "$d" "$s.$st" "$(tail -1 t.$s.$st)" >> steps_ln.tsv; rm t.$s.$st
    done
  done'
echo 0 > "$W/graph/$SET.ln.done"
log "end whole-graph genotype cos $SET: $(ls "$W"/graph/$SET/*/steps_ln.tsv | wc -l) regions"
