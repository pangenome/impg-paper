#!/usr/bin/env bash
# Step 6, Fig. 3a-b: from the sequences to a pangenome graph. Usage: 06-graph.sh SUB
# a) impg partition (BED: partitions, coverage, bp in two partitions) and impg partition -o gfa (one graph per partition,
#    pggb engine) then impg lace (--fill-gaps 2), on the 4 PAF sets (FastGA none; wfmash none, giant:0.99,
#    tree:5:2:0.05) and on the SYNG index (S. cerevisiae haplotypes only); gfa_check.py checks that every laced path
#    spells its input sequence.
# b) chrV of every haplotype (contigs chrV and chrV_N): impg graph (FastGA + pggb engine) and PGGB 0.7.4, each with
#    its own aligner and default settings; variants on REF_HAP chrV from impg gfa2vcf (POVU) and from PGGB -V (vg
#    deconstruct), both split with bcftools norm -m -any and compared by type (vcf_compare.py).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SUB=$1
A=$ROOT/analysis/$SUB
G=$A/graph
FA=$ROOT/input/$SUB.fa
SFA=$ROOT/input/$SUB-cer.fa
SYNG=$ROOT/syng/$SUB-cer/$SUB-cer.syng
W=100000
D=$MERGE_D
T=$A/steps.tsv
mkdir -p "$G"
log "start 06-graph: subset $SUB, partition -w $W -d $D, impg $IMPG, PGGB $TOOLS/pggb"
[ -s "$A/inputs.tsv" ] || { log "missing $A/inputs.tsv: run 03-index.sh first"; exit 1; }

# a) partition + lace
{ awk -F'\t' '$1 ~ /\.paf$/' "$A/inputs.tsv"; printf 'syng\t%s\tNA\n' "$SYNG"; } > "$G/inputs.tsv"
# a failing input set does not stop the others or part b: its exit status is logged and the script exits 1 at the end
failed=()
while IFS=$'\t' read -r label file idx <&4; do
  set +e
  (
  set -e
  O=$G/$label; rm -rf "$O/gfa"; mkdir -p "$O/gfa"
  if [ "$label" = syng ]; then src=(-a "$file" --sequence-files "$SFA"); seqs=$SFA
  else src=(-a "$file" -i "$idx" --sequence-files "$FA"); seqs=$FA; fi
  timed "$T" "graph.$label.partition.bed" "$IMPG" partition "${src[@]}" -w $W -d $D -o bed --output-folder "$O" -t "$THREADS" > "$O/partition.bed.log" 2>&1
  python3 -I "$HERE/partition_stats.py" "$O/partitions.bed" "$seqs.fai" > "$O/partition.stats.tsv"
  log "$label partitions: $(tail -1 "$O/partition.stats.tsv" | tr '\t' ' ')"
  timed "$T" "graph.$label.partition.gfa" "$IMPG" partition "${src[@]}" -w $W -d $D -o gfa --separate-files --output-folder "$O/gfa" --deterministic -t "$THREADS" > "$O/partition.gfa.log" 2>&1
  find "$O/gfa" -name '*.gfa' | sort -V > "$O/gfa.list"
  log "$label: $(wc -l < "$O/gfa.list") partition graphs"
  timed "$T" "graph.$label.lace" "$IMPG" lace -l "$O/gfa.list" -o "$O/laced.gfa" --compress none --sequence-files "$seqs" --fill-gaps 2 --deterministic -t "$THREADS" > "$O/lace.log" 2>&1
  timed "$T" "graph.$label.check" python3 -I "$HERE/gfa_check.py" "$O/laced.gfa" "$seqs" > "$O/laced.check.tsv" 2> "$O/laced.check.log"
  log "$label laced graph: $(tail -1 "$O/laced.check.tsv" | tr '\t' ' ')"
  )
  rc=$?
  set -e
  [ $rc -eq 0 ] || { failed+=("$label"); log "$label: partition and lace failed with exit $rc (see $G/$label/*.log)"; }
done 4< "$G/inputs.tsv"

# b) chrV: impg graph vs PGGB
C=$G/chrV; mkdir -p "$C"
grep -P '#chrV(_\d+)?\t' "$FA.fai" | cut -f1 > "$C/contigs.txt"
samtools faidx "$FA" -r "$C/contigs.txt" | "$TOOLS/bgzip" -@ 8 > "$C/chrV.fa.gz"
samtools faidx "$C/chrV.fa.gz"
NHAP=$(cut -d'#' -f1,2 "$C/contigs.txt" | sort -u | wc -l)
log "chrV: $(wc -l < "$C/contigs.txt") contigs of $NHAP haplotypes, $(awk '{s += $2} END {print s}' "$C/chrV.fa.gz.fai") bp"
timed "$T" graph.chrV.impg.graph "$IMPG" graph --sequence-files "$C/chrV.fa.gz" -g "$C/impg.gfa" --temp-dir "$C" --deterministic -t "$THREADS" > "$C/impg.graph.log" 2>&1
REFP=$(awk -F'\t' -v h="$REF_HAP#chrV" '$1 == "P" && index($2, h) == 1 {print $2; exit}' "$C/impg.gfa")
[ -n "$REFP" ] || { log "no $REF_HAP#chrV path in $C/impg.gfa"; exit 1; }
timed "$T" graph.chrV.impg.gfa2vcf "$IMPG" gfa2vcf -g "$C/impg.gfa" -r "$REFP" -o "$C/impg.vcf" -t "$THREADS" > "$C/impg.gfa2vcf.log" 2>&1 \
  || { failed+=(chrV.gfa2vcf); log "chrV impg gfa2vcf failed: $(grep ERROR "$C/impg.gfa2vcf.log" | tail -1)"; rm -f "$C/impg.vcf"; }
rm -rf "$C/pggb"
# -p 75: the default -p 90 leaves S. kudriavzevii (about 80% identity to S. cerevisiae) unaligned
timed "$T" graph.chrV.pggb env PATH="$TOOLS:$PATH" pggb -i "$C/chrV.fa.gz" -o "$C/pggb" -n "$NHAP" -p 75 -t "$THREADS" -V "${REF_HAP%%#*}" -D "$C/pggb-tmp" > "$C/pggb.log" 2>&1
PGFA=$(ls "$C"/pggb/*.final.gfa); PVCF=$(ls "$C"/pggb/*.final.*.vcf)
log "PGGB graph $PGFA, VCF $PVCF"
for v in impg pggb; do
  in=$C/impg.vcf; [ $v = pggb ] && in=$PVCF
  [ -s "$in" ] || continue
  "$TOOLS/bcftools" norm -m -any "$in" -Ov -o "$C/$v.norm.vcf" 2> "$C/$v.norm.log"
  log "$v VCF: $(grep -vc '^#' "$C/$v.norm.vcf") records after splitting, CHROM $(grep -v '^#' "$C/$v.norm.vcf" | cut -f1 | sort | uniq -c | tr -s ' ' | paste -sd,)"
done
if [ -s "$C/impg.norm.vcf" ]; then
  python3 -I "$HERE/vcf_compare.py" "$C/impg.norm.vcf" "$C/pggb.norm.vcf" > "$C/vcf_compare.tsv"
  cat "$C/vcf_compare.tsv" >&2
  # strict haplotype-aware comparison (user 2026-12-12, experiments/indel-concordance): vcfwave + bcftools norm -f,
  # vcfbub -l 0 -a 10000 on both VCFs, rtg vcfeval per haplotype, impg and PGGB each against minimap2 calls; writes $C/strict/strict.tsv
  D_IC=$HERE/indel-concordance
  STRICT_POP=${STRICT_POP:-vcfbub} TOOLS="$TOOLS" bash "$D_IC/strict-compare.sh" "$C/impg.vcf" "$C/impg.gfa" "$PVCF" "$PGFA" "$C/chrV.fa.gz" "$REFP" "$C/strict" > "$C/strict.log" 2>&1 \
    || { failed+=(chrV.strict); log "chrV strict comparison failed, see $C/strict.log"; }
  [ -s "$C/strict/strict.tsv" ] && cat "$C/strict/strict.tsv" >&2
fi
for g in "$C/impg.gfa" "$PGFA"; do python3 -I "$HERE/gfa_check.py" "$g" "$C/chrV.fa.gz"; done > "$C/gfa.check.tsv" 2> "$C/gfa.check.log"
cat "$C/gfa.check.tsv" >&2
log "end 06-graph: ${#failed[@]} input sets failed: ${failed[*]:-none}"
[ ${#failed[@]} -eq 0 ]
