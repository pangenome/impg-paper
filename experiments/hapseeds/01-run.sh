#!/usr/bin/env bash
# One FastGA configuration on yeast12, from the all-pairs alignment to the laced graph. Usage: 01-run.sh CONFIG
# CONFIG: default | mm11 | hapseeds | hapseeds_mm11 (flags in config.sh). On lambda01, after 00-build.sh.
# 1) impg align as yeast235/02-align.sh made the paper's FastGA PAF (+ the flags), then paf_stats.py
# 2) impg index, impg depth on the S288C nuclear chromosomes (direct, no -x), species_depth.py as experiments/figures
# 3) impg partition -o gfa and impg lace as yeast235/06-graph.sh, gfa_check.py on the laced graph
# 4) chrV graphs: impg graph on chrV.fa with the same flags (as graph-sharing/02-hapseeds.sh), and impg graph -a on
#    the step 1 PAF cut to the chrV contigs (as graph-sharing impg.paf.fastga_allpairs); sharing along S288C#0#chrV
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cfg=$1; flags=$(flags_of "$cfg"); O=$W/$cfg; T=$W/steps.tsv; S=$W/scripts
rm -rf "$O"; mkdir -p "$O" "$W/tmp"
log "config $cfg flags '$flags'; impg $IMPG ($($IMPG --version)); input $FA ($(wc -l < "$FA.fai") contigs, $(awk '{s += $2} END {print s}' "$FA.fai") bp); threads $THREADS; CPUs $CPUS"
# 1) alignment
run "$T" "$cfg.align" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
  --temp-dir "$W/tmp" -t "$THREADS" -v 2 $flags > "$O/align.log" 2>&1
P=$O/aln/alignments.paf
log "FastGA call: $(grep -m1 'Calling FastGA' "$O/align.log")"
log "PAF $P: $(wc -l < "$P") records, $(stat -c %s "$P") bytes, md5 $(md5sum < "$P" | cut -c1-8)"
python3 -I "$S/paf_stats.py" "$P" "$SPECIES" "$FA.fai" "$O/paf"
# 2) index and depth
run "$T" "$cfg.index" "$IMPG" index -a "$P" -i "$O/index.impg" --sequence-files "$FA" -f -t "$THREADS" > "$O/index.log" 2>&1
run "$T" "$cfg.depth" "$IMPG" depth -a "$P" -i "$O/index.impg" -b "$REFBED" -O "$O/region" -t "$THREADS" > "$O/depth.log" 2>&1
log "depth: $(grep -vc '^#' "$O/region.depth.tsv") rows"
python3 -I "$S/species_depth.py" "$O/region.depth.tsv" "$SPECIES" 1000 > "$O/species_depth.1kb.tsv"
python3 -I "$S/species_depth.py" "$O/region.depth.tsv" "$SPECIES" 1000000000 > "$O/species_depth.chrom.tsv"
# 3) partition and lace
mkdir -p "$O/gfa"
run "$T" "$cfg.partition.gfa" "$IMPG" partition -a "$P" -i "$O/index.impg" --sequence-files "$FA" -w 100000 -d 20k -o gfa \
  --separate-files --output-folder "$O/gfa" --deterministic -t "$THREADS" > "$O/partition.gfa.log" 2>&1
find "$O/gfa" -name '*.gfa' | sort -V > "$O/gfa.list"
log "$cfg: $(wc -l < "$O/gfa.list") partition graphs"
run "$T" "$cfg.lace" "$IMPG" lace -l "$O/gfa.list" -o "$O/laced.gfa" --compress none --sequence-files "$FA" --fill-gaps 2 \
  --deterministic -t "$THREADS" > "$O/lace.log" 2>&1
run "$T" "$cfg.check" python3 -I "$ROOT/scripts/gfa_check.py" "$O/laced.gfa" "$FA" > "$O/laced.check.tsv" 2> "$O/laced.check.log"
log "laced graph: $(tail -1 "$O/laced.check.tsv" | tr '\t' ' ')"
rm -rf "$O/gfa"   # 1 GB-scale partition graphs; the list, the laced graph and the check stay
"$S/03-chrV.sh" "$cfg"
log "end $cfg"
