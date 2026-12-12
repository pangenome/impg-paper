#!/usr/bin/env bash
# Middle-way candidates between the default and haplotype seeds + 1:1 (CANDS in config.sh), each: impg align as 01-run.sh
# with the candidate's flags, paf_stats.py, impg index and depth with species_depth.py, and the chrV graph from the PAF
# cut to chrV (impg graph -a, as 03-chrV.sh) with its sharing. No partition. Usage: 05-candidates.sh [NAME...]  (on lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
S=$W/scripts; T=$W/cand_steps.tsv
names=("$@"); [ ${#names[@]} -gt 0 ] || mapfile -t names < <(cut -d'|' -f1 <<< "$CANDS")
fail=0
for cfg in "${names[@]}"; do
  flags=$(cand_flags "$cfg"); O=$W/cand/$cfg; rm -rf "$O"; mkdir -p "$O"
  log "candidate $cfg flags '$flags'"
  if ! run "$T" "$cfg.align" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
       --temp-dir "$W/tmp" -t "$THREADS" -v 2 $flags > "$O/align.log" 2>&1; then
    log "$cfg: impg align failed: $(grep -m1 -i error "$O/align.log")"; fail=1; continue
  fi
  P=$O/aln/alignments.paf
  log "$cfg FastGA calls: $(grep -c 'Calling FastGA' "$O/align.log"), first: $(grep -m1 -o 'FastGA -1:.*' "$O/align.log" | sed 's#/[^ ]*/##g')"
  log "$cfg PAF: $(wc -l < "$P") records, md5 $(md5sum < "$P" | cut -c1-8)"
  python3 -I "$S/paf_stats.py" "$P" "$SPECIES" "$FA.fai" "$O/paf"
  run "$T" "$cfg.index" "$IMPG" index -a "$P" -i "$O/index.impg" --sequence-files "$FA" -f -t "$THREADS" > "$O/index.log" 2>&1
  run "$T" "$cfg.depth" "$IMPG" depth -a "$P" -i "$O/index.impg" -b "$REFBED" -O "$O/region" -t "$THREADS" > "$O/depth.log" 2>&1
  python3 -I "$S/species_depth.py" "$O/region.depth.tsv" "$SPECIES" 1000000000 > "$O/species_depth.chrom.tsv"
  awk -F'\t' 'NR == FNR {c[$1] = 1; next} ($1 in c) && ($6 in c)' "$CHRV.fai" "$P" > "$O/chrV.allpairs.paf"
  run "$T" "$cfg.chrV.paf" "$IMPG" graph --sequence-files "$CHRV" --deterministic -t 16 --temp-dir "$W/tmp" \
    -a "$O/chrV.allpairs.paf" -g "$O/chrV.paf.gfa" > "$O/chrV.paf.log" 2>&1
  python3 -I "$ROOT/scripts/gfa_check.py" "$O/chrV.paf.gfa" "$CHRV" > "$O/chrV.paf.check.tsv" 2> "$O/chrV.paf.check.log"
  python3 -I "$S/sharing_track.py" "$O/chrV.paf.gfa" 'S288C#0#chrV' > "$O/chrV.paf.track.tsv"
  python3 -I "$S/track_stats.py" "$SPECIES" "$cfg.chrV.paf=$O/chrV.paf.track.tsv" > "$O/sharing.tsv"
  rm -f "$O/chrV.paf.gfa" "$O/index.impg"
  log "end $cfg: $(tail -1 "$O/sharing.tsv" | tr '\t' ' ')"
done
log "candidates done, any failed: $fail"
exit $fail
