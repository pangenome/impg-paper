#!/usr/bin/env bash
# impg SYNG path, one chromosome, the pilot samples. Panel = the same sequences COSIGT aligns: the chromosome partition
# (02-partition.sh, 38 HPRCy1 samples + CHM13) and COSIGT's GRCh38 chromosome (grch38#1#CHR).
# 1. impg syng (defaults: syncmer length 63, smer 8) on the panel of the chromosome. The GRCh38 chromosome is cut from REF
#    and renamed as COSIGT's pansnspec_target rule does (samtools faidx REF CHR, header grch38#1#CHR).
# 2. Reads = the union over the chromosome's regions of the reads COSIGT recruits (its samtools_fasta_mapped and
#    kfilt_filter_unmapped outputs), each read once (identical header and sequence), impg map -o pack and -o gaf.
# 3. impg genotype-infer --target-bed (every CMRG region of the chromosome typed independently), ploidy 2, --stitch none
#    (one haplotype pair per region, as COSIGT reports), with two candidate rules fixed before any run:
#    "old" = --min-span-fraction 0.8 --min-anchor-ratio 0 (the paper rule until the #406 fix merges, user 2026-12-12),
#    "default" = impg main defaults (0.3, 0.02).
# Every step is timed into steps.tsv. Writes DIR/done with 0 at the end.
# Usage: [SAMPLES=... SFX=...] 06-syng.sh CHR THREADS [index]   (index: build the SYNG index only)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
C=$1; T=$2; ONLY=${3:-}
R=$W/cosigt-run/results; D=$SYNGD/$C; mkdir -p "$D"; cd "$D"
# full run: the pilot SYNG index of the chromosome is reused (impg aebe6c2..4c9ab4f1 change no index-building code: src/syng.rs,
# src/syng_parallel.rs and the syng dependency are the same), linked read only
if [ -n "${FULL:-}" ] && [ ! -e panel.syng.done ]; then for f in "$W/syng/$C"/panel.* "$W/syng/$C"/grch38.fa.gz*; do ln -sfn "$f" .; done; fi
TAB=$D/steps.tsv
[ -s targets.bed ] || { awk -v c="$C" -v OFS='\t' '$1 == c {print "grch38#1#" $1, $2, $3, $1 "_" $2 "_" $3}' "$RES/cmrgs_refined.hprcy1.bed" > targets.bed.part; mv targets.bed.part targets.bed; }
log "start SYNG path $C: $(wc -l < targets.bed) regions, impg $IMPG_BIN ($("$IMPG_BIN" --version))"
[ -s grch38.fa.gz.fai ] || { samtools faidx "$REF" "$C" | sed "1 s/^.*$/>grch38#1#$C/" | bgzip -c > grch38.fa.gz; samtools faidx grch38.fa.gz; }
if [ ! -s panel.syng.done ]; then
  cat "$PART/$C.fa.gz" grch38.fa.gz > panel.fa.gz   # two bgzip files concatenated = one valid gzip stream
  log "$C panel: $(cat "$PART/$C.fa.gz.fai" grch38.fa.gz.fai | wc -l) sequences, $(cat "$PART/$C.fa.gz.fai" grch38.fa.gz.fai | awk '{s += $2} END {print s}') bp"
  timed "$TAB" "$C.syng" "$IMPG_BIN" syng -f panel.fa.gz -o panel -t "$T" -v 1 > syng.log 2>&1
  rm panel.fa.gz; echo done > panel.syng.done
fi
log "$C index: $(du -cb panel.* | tail -1 | cut -f1) bytes"
[ "$ONLY" != index ] || exit 0
for s in $SAMPLES; do
  [ ! -s "$s.syng.done" ] || { log "$C $s: done before, kept"; continue; }
  : > "$s.reads.list"
  while read -r g st en r; do
    m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
    [ -s "$m" ] && [ -e "$u" ] || { log "$C $s $r: COSIGT read files missing"; exit 1; }
    echo "$m" >> "$s.reads.list"; echo "$u" >> "$s.reads.list"
  done < targets.bed
  xargs zcat < "$s.reads.list" | awk '/^>/ {h = $0; next} {k = h "\t" $0; if (!(k in seen)) {seen[k] = 1; print h; print $0; n++} else d++} END {print n + 0, d + 0 > "/dev/stderr"}' > "$s.fa" 2> "$s.dedup.txt"
  log "$C $s: $(cut -d' ' -f1 "$s.dedup.txt") reads kept, $(cut -d' ' -f2 "$s.dedup.txt") duplicates across overlapping regions left out"
  timed "$TAB" "$s.map.pack" "$IMPG_BIN" map -a panel -q "$s.fa" -o pack -O "$s.pack" -t "$T" > "$s.map.pack.log" 2>&1
  timed "$TAB" "$s.map.gaf" "$IMPG_BIN" map -a panel -q "$s.fa" -o gaf -O "$s.gaf" -t "$T" > "$s.map.gaf.log" 2>&1
  for rule in ${SYNG_RULES:-old default}; do   # full run: SYNG_RULES=default (#406 merged, the old rule is gone from the paper)
    opt=""; [ $rule = old ] && opt="--min-span-fraction 0.8 --min-anchor-ratio 0"
    timed "$TAB" "$s.infer.$rule" "$IMPG_BIN" genotype-infer -a panel -p "$s.pack" --gaf "$s.gaf" --target-bed targets.bed --ploidy 2 --stitch none $opt \
      --sequence-files "$PART/$C.fa.gz" grch38.fa.gz -t "$T" -O "$s.$rule.calls.tsv" > "$s.infer.$rule.log" 2>&1
    log "$C $s $rule: $(grep -vc '^#' "$s.$rule.calls.tsv") call rows, $(grep -c 'NO_CALL' "$s.$rule.calls.tsv") NO_CALL"
  done
  rm "$s.fa"
  echo 0 > "$s.syng.done"
done
echo 0 > "done$SFX"
log "end SYNG path $C"
