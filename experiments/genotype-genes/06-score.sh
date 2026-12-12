#!/usr/bin/env bash
# Score impg (new and old defaults) and COSIGT on one region set, all 9 samples.
# 1. COSIGT shards are merged into one results tree of symlinks (cp -rs), genotyping (<SET>.geno) and truth (<SET>.truth).
# Tools: impg SYNG new and old defaults, impg graph path (graph_region.sh, then 16-graph-lennorm.sh: genotype cos on the whole region graph, raw and length-normalized), COSIGT.
# 2. Score A: genotype-cosigt's genotype_score.py (unchanged) per tool; COSIGT calls converted with cosigt_to_mosaic.py.
# 3. Per-window agreement (agreement.py) of each impg setting with COSIGT.
# 4. Score B: COSIGT-defined QV (genotype-cosigt cosigt_qv.py, unchanged) with the truth graphs of this set, as
#    genotype-cosigt/cosigt_qv.sh does it: odgi flip/paths in COSIGT's odgi container, compute_qv in its edlib container.
# Usage: 06-score.sh SET   (lambda01; CORES = taskset core list)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1
O=$W/score/$SET; M=$W/cosigt-runs/$SET.merged; BED=$W/regions/$SET.refined.bed
ODGI=$G/cosigt/cosigt_smk/.snakemake/singularity/0e337caa17af96219156ee4b1ba6847f.simg   # docker://pangenome/odgi:1753347183
EDLIB=$G/containers/edlib_1.2.7.sif
mkdir -p "$O" "$M/geno/results" "$M/truth/results"
log "start score $SET: shards $(ls -d "$W"/cosigt-runs/$SET.geno.[0-9]* | xargs -n1 basename | paste -sd" "), regions $BED ($(wc -l < "$BED"))"
# every shard directory cosigt-runs/SET.{geno,truth}.N (stopped shards are moved to cosigt-runs/stopped/)
for k in geno truth; do
  for r in "$W"/cosigt-runs/$SET.$k.[0-9]*; do
    [ "$(cat "$r/done")" = 0 ] || log "COSIGT $(basename "$r") exited $(cat "$r/done") (failed regions are counted below)"
    for d in bedtools cosigt pggb; do [ ! -d "$r/results/$d" ] || cp -rsn "$r/results/$d" "$M/$k/results/"; done
  done
done
# 2. score A
mkdir -p "$O/mosaic"
for s in $SAMPLES; do
  python3 -I "$G/scripts/cosigt_to_mosaic.py" "$M/geno/results" "$s" "$BED" "S288C#0#" > "$O/mosaic/cosigt.$s.tsv" 2> "$O/mosaic/cosigt.$s.log"
  log "COSIGT $s: $(tail -1 "$O/mosaic/cosigt.$s.log")"
  python3 -I "$S/graph_to_mosaic.py" "$W/graph/$SET" "$BED" "$s" cos_whole > "$O/mosaic/impg_graph.$s.tsv" 2> "$O/mosaic/impg_graph.$s.log"
  log "impg graph path $s: $(tail -1 "$O/mosaic/impg_graph.$s.log")"
  python3 -I "$S/graph_to_mosaic.py" "$W/graph/$SET" "$BED" "$s" cos_ln > "$O/mosaic/impg_graph_ln.$s.tsv" 2> "$O/mosaic/impg_graph_ln.$s.log"
  log "impg graph path, length-normalized $s: $(tail -1 "$O/mosaic/impg_graph_ln.$s.log")"
  python3 -I "$S/graph_to_mosaic.py" "$W/graph/$SET" "$BED" "$s" cos_wq > "$O/mosaic/impg_graph_wq.$s.tsv" 2> "$O/mosaic/impg_graph_wq.$s.log"
  log "impg graph path, impg 51866e0 weight-queries and target path $s: $(tail -1 "$O/mosaic/impg_graph_wq.$s.log")"
done
# mosaic of tool T for sample S
mos() { case $1 in placeholder) echo "$O/mosaic/placeholder.tsv";; impg_new) echo "$W/impg/$SET.new.51866e0/$2.mosaic.tsv";; impg_new_0e25462) echo "$W/impg/$SET.new/$2.mosaic.tsv";;
  impg_old) echo "$W/impg/$SET.old.51866e0/$2.mosaic.tsv";; impg_graph|impg_graph_ln|impg_graph_wq|cosigt) echo "$O/mosaic/$1.$2.tsv";; esac; }
IMPG_TOOLS="impg_new impg_new_0e25462 impg_old impg_graph impg_graph_ln impg_graph_wq"
# placeholder: every region called S288C#0/S288C#0, scored only to learn which regions are scorable (both true haplotypes
# have a homologous interval), independently of any tool's call
awk -F'\t' -v OFS='\t' '{w = "S288C#0#" $1; for (p = 0; p < 2; p++) print p, $1 "_" $2 "_" $3, w, $2, $3, w, $2, $3, "+"}' "$BED" > "$O/mosaic/placeholder.tsv"
for t in placeholder $IMPG_TOOLS cosigt; do
  spec=""
  for s in $SAMPLES; do
    m=$(mos $t $s)
    [ -s "$m" ] || { log "empty mosaic $m"; exit 1; }
    spec+="$s=$m=$(truth_of "$s") "
  done
  timed "$O/steps.tsv" "scoreA.$t" taskset -c "$CORES" python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/A.$t" "$spec" > "$O/A.$t.log" 2>&1
done
# 3. agreement
for t in $IMPG_TOOLS; do
  python3 -I "$G/scripts/agreement.py" "$t" "$O/A.$t/windows.tsv" cosigt "$O/A.cosigt/windows.tsv" "$O/agreement.$t.tsv" > "$O/agreement.$t.summary.tsv" 2> "$O/agreement.$t.log"
  log "agreement $t vs COSIGT: $(cat "$O/agreement.$t.log")"
done
# 4. score B
Q=$O/B; mkdir -p "$Q/flipped"
cut -f1-3 "$BED" | while IFS=$'\t' read -r c s e; do
  r=${c}_${s}_${e}; og=$M/truth/results/pggb/$c/$r/$r.og
  if [ ! -s "$og" ]; then log "$r: no truth graph"; continue; fi
  [ -s "$Q/flipped/$r.flipped.fasta" ] && continue
  apptainer exec -B "$W" "$ODGI" bash -c "set -euo pipefail; odgi paths -i '$(readlink -f "$og")' -L | grep 'S288C#0#' > '$Q/flipped/$r.ref_path.txt'; odgi flip -i '$(readlink -f "$og")' -o - --ref-flips '$Q/flipped/$r.ref_path.txt' | odgi paths -i - -f | sed 's/_inv\$//g' > '$Q/flipped/$r.flipped.fasta.tmp'"
  mv "$Q/flipped/$r.flipped.fasta.tmp" "$Q/flipped/$r.flipped.fasta"
done
log "flipped truth FASTAs: $(ls "$Q"/flipped/*.flipped.fasta | wc -l) of $(wc -l < "$BED") regions"
spec=""
for s in $SAMPLES; do spec+="cosigt=$s=cosigt:$M/geno/results "; for t in $IMPG_TOOLS; do spec+="$t=$s=$(mos $t $s) "; done; done
timed "$O/steps.tsv" B.prepare python3 -I "$G/scripts/cosigt_qv.py" prepare "$Q/flipped" "$M/geno/results" "$BED" "$PFA" "$Q" $spec 2> "$Q/prepare.log"
grep -E "regions kept|distinct sequences" "$Q/prepare.log" | cut -c1-2000 >&2
N=$(taskset -c "$CORES" nproc)
timed "$O/steps.tsv" B.compute_qv taskset -c "$CORES" apptainer exec -B "$W" "$EDLIB" bash -c "set -euo pipefail; xargs -P $N -L 1 sh -c 'q=\$(/opt/compute_qv \"\$0\" \"\$1\"); printf \"%s\t%s\t%s\n\" \"\$0\" \"\$1\" \"\$q\"' < '$Q/pairs.tsv' > '$Q/qv.tsv'"
[ "$(wc -l < "$Q/qv.tsv")" = "$(wc -l < "$Q/pairs.tsv")" ] || { log "qv.tsv has $(wc -l < "$Q/qv.tsv") rows for $(wc -l < "$Q/pairs.tsv") pairs"; exit 1; }
timed "$O/steps.tsv" B.assemble python3 -I "$G/scripts/cosigt_qv.py" assemble "$Q" 2> "$Q/assemble.log"
column -t "$Q/qv_summary.tsv" >&2
log "end score $SET"
