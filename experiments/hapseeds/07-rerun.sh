#!/usr/bin/env bash
# With impg 23bb688 (sweepga b2ebf62, fastga-rs e5dcf02, FASTGA 436bdeb: GIXmake k-mer split in bounds): the default and
# hapseeds_mm11 alignments again (md5 against 01-run.sh), then partition -o gfa, lace and gfa_check on the hapseeds_mm11 PAF,
# which failed with a38babd in partition 304. Usage: 07-rerun.sh   (on lambda01, after 01-run.sh)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
IMPG=$W/impg-23bb688/target/release/impg; T=$W/rerun_steps.tsv; R=$W/rerun
log "impg $IMPG ($($IMPG --version), $(git -C "$W/impg-23bb688" rev-parse --short HEAD))"
for cfg in default hapseeds_mm11; do
  O=$R/$cfg; rm -rf "$O"; mkdir -p "$O"
  run "$T" "$cfg.align" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
    --temp-dir "$W/tmp" -t "$THREADS" -v 2 $(flags_of "$cfg") > "$O/align.log" 2>&1
  a=$(md5sum < "$O/aln/alignments.paf" | cut -c1-32); b=$(md5sum < "$W/$cfg/aln/alignments.paf" | cut -c1-32)
  log "$cfg: PAF md5 $a with 23bb688, $b with a38babd: $([ "$a" = "$b" ] && echo same || echo DIFFERENT)"
done
O=$R/hapseeds_mm11; P=$O/aln/alignments.paf
run "$T" hapseeds_mm11.index "$IMPG" index -a "$P" -i "$O/index.impg" --sequence-files "$FA" -f -t "$THREADS" > "$O/index.log" 2>&1
mkdir -p "$O/gfa"
run "$T" hapseeds_mm11.partition.gfa "$IMPG" partition -a "$P" -i "$O/index.impg" --sequence-files "$FA" -w 100000 -d 20k -o gfa \
  --separate-files --output-folder "$O/gfa" --deterministic -t "$THREADS" > "$O/partition.gfa.log" 2>&1
find "$O/gfa" -name '*.gfa' | sort -V > "$O/gfa.list"
log "hapseeds_mm11: $(wc -l < "$O/gfa.list") partition graphs; partition 304: $(ls "$O/gfa" | grep -c '^partition304\.gfa$') gfa"
run "$T" hapseeds_mm11.lace "$IMPG" lace -l "$O/gfa.list" -o "$O/laced.gfa" --compress none --sequence-files "$FA" --fill-gaps 2 \
  --deterministic -t "$THREADS" > "$O/lace.log" 2>&1
run "$T" hapseeds_mm11.check python3 -I "$ROOT/scripts/gfa_check.py" "$O/laced.gfa" "$FA" > "$O/laced.check.tsv" 2> "$O/laced.check.log"
log "laced graph: $(tail -1 "$O/laced.check.tsv" | tr '\t' ' ')"
log "partition304.gfa paths: $(awk -F'\t' '$1 == "P" {printf "%s ", $2}' "$O/gfa/partition304.gfa")"
rm -rf "$O/gfa"
log "end 07-rerun"
