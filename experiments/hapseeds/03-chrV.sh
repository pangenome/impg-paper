#!/usr/bin/env bash
# Step 4 of 01-run.sh, also run alone: chrV graphs of one configuration, impg graph on chrV.fa with the configuration's
# flags (as graph-sharing/02-hapseeds.sh) and impg graph -a on the 01-run.sh PAF cut to the chrV contigs (as graph-sharing
# impg.paf.fastga_allpairs), then sharing along S288C#0#chrV. Usage: 03-chrV.sh CONFIG   (on lambda01, after the PAF exists)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cfg=$1; flags=$(flags_of "$cfg"); O=$W/$cfg; T=$W/steps.tsv; S=$W/scripts; P=$O/aln/alignments.paf
[ -s "$P" ] || { log "missing $P"; exit 1; }
awk -F'\t' 'NR == FNR {c[$1] = 1; next} ($1 in c) && ($6 in c)' "$CHRV.fai" "$P" > "$O/chrV.allpairs.paf"
log "chrV PAF: $(wc -l < "$O/chrV.allpairs.paf") records"
G=("$IMPG" graph --sequence-files "$CHRV" --deterministic -t 16 --temp-dir "$W/tmp")
run "$T" "$cfg.chrV.graph" "${G[@]}" $flags --debug-dir "$O/chrV.graph.debug" -g "$O/chrV.graph.gfa" > "$O/chrV.graph.log" 2>&1
run "$T" "$cfg.chrV.paf" "${G[@]}" -a "$O/chrV.allpairs.paf" -g "$O/chrV.paf.gfa" > "$O/chrV.paf.log" 2>&1
for g in graph paf; do
  python3 -I "$ROOT/scripts/gfa_check.py" "$O/chrV.$g.gfa" "$CHRV" > "$O/chrV.$g.check.tsv" 2> "$O/chrV.$g.check.log"
  python3 -I "$S/sharing_track.py" "$O/chrV.$g.gfa" 'S288C#0#chrV' > "$O/chrV.$g.track.tsv"
done
python3 -I "$S/track_stats.py" "$SPECIES" "$cfg.chrV.graph=$O/chrV.graph.track.tsv" "$cfg.chrV.paf=$O/chrV.paf.track.tsv" > "$O/sharing.tsv"
python3 -I "$S/paf_cover.py" "$O/chrV.graph.debug/raw.paf" 'S288C#0#chrV' > "$O/chrV.graph.raw_cover.tsv"
cat "$O/sharing.tsv" >&2
log "end chrV $cfg"
