#!/usr/bin/env bash
# impg graph path, one CMRG region, the pilot samples. Same inputs as COSIGT (04-cosigt-inputs.sh outputs):
# 1. impg query -o gfa (impg main, default graph engine) on COSIGT's minimap2 PAF of the chromosome, region
#    grch38#1#CHR:START-END, -d 200000 (COSIGT's merge distance), sequences = the chromosome partition + COSIGT's GRCh38
#    chromosome, restricted (--subset-sequence-list) to the contigs COSIGT kept for the region (flagger + 1 kb flank
#    filter, its *.noblck.merged.filtered.bedpe.gz) plus grch38#1#CHR, so both genotypers choose among the same haplotypes.
# 2. Reads exactly as COSIGT recruits them (its samtools_fasta_mapped and kfilt_filter_unmapped outputs), aligned as COSIGT
#    aligns them (bwa-mem2 2.2.1 mem -p -h 10000 -c 500, COSIGT container) to the graph's path sequences, projected with
#    gfainject 0.2.1 --alt-hits 10000 (COSIGT container); COSIGT's coordinate sort and CRAM round trip are left out.
# 3. impg project --gfa --gaf --graph-contribution-model length-normalized --weight-queries (COSIGT's gafpack --len-scale
#    --weight-queries, impg #422), then impg genotype cos --graph --proj --ploidy 2 --top-n 1 --graph-contribution-model
#    length-normalized --target-path GRCH38_P_LINE (the graph's GRCh38 path, whose name ends in :start-end, impg #421).
# Every step is timed (wall s, peak RSS KiB) into steps.tsv. Writes DIR/done with 0 at the end.
# GRAPH_ONLY=1 stops after the graph (graph.done); a later run reuses it.
# Usage: [SAMPLES=... SFX=...] [GRAPH_ONLY=1] 05-graph-region.sh CHR START END
set -euxo pipefail
source "$(dirname "$0")/config.sh"
C=$1; ST=$2; EN=$3; r=${C}_${ST}_${EN}
R=$W/cosigt-run/results; D=$GRAPH/$r; mkdir -p "$D"; cd "$D"
BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg; SAM=$CS/396a7defa7848f99bccc0875e7de0d95.simg
T=$D/steps.tsv; [ -s graph.done ] || : > "$T"
step() { local n=$1 tf; shift; tf=$(mktemp -p "$D"); local rc=0; /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" bash -c "$*" || rc=$?; printf '%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 "$tf")" >> "$T"; rm -f "$tf"; return "$rc"; }
BP=$R/impg/$C/$r/$r.noblck.merged.filtered.bedpe.gz
[ -s "$R/bedtools/getfasta/$C/$r/$r.fasta.gz.fai" ] || { log "$r: COSIGT made no allele FASTA"; exit 1; }
{ zcat "$BP" | cut -f1 | sort -u; echo "grch38#1#$C"; } > subset.txt
log "start graph path $r: COSIGT kept $(zcat "$BP" | wc -l) intervals on $(($(wc -l < subset.txt) - 1)) contigs, its FASTA has $(wc -l < "$R/bedtools/getfasta/$C/$r/$r.fasta.gz.fai") sequences"
# impg defect: --sequence-files refuses .fa.gz next to .fasta.gz ("Mixed file types not supported", sequence_index.rs
# compares the literal extensions), so COSIGT's GRCh38 chromosome is linked under a .fa.gz name (same bytes)
mkdir -p "$W/graph-ref"; for x in "" .fai .gzi; do [ -e "$W/graph-ref/$C.grch38.fa.gz$x" ] || ln -sfn "$R/minimap2/$C/$C.fasta.gz$x" "$W/graph-ref/$C.grch38.fa.gz$x"; done   # links made by the pilot, kept (concurrent ln -sfn can fail)
if [ ! -s graph.done ]; then
step query "'$IMPG_BIN' query -a '$R/minimap2/$C/$C.paf.gz' -i '$IDX/$C.impg' -r 'grch38#1#$C:$ST-$EN' -d 200000 --subset-sequence-list subset.txt --sequence-files '$PART/$C.fa.gz' '$W/graph-ref/$C.grch38.fa.gz' -o gfa --force-large-region -O g.gfa -t 1 -v 1 > query.log 2>&1"
python3 -I "$S/gfa_paths.py" g.gfa > paths.fa 2> paths.log
echo 0 > graph.done
fi
TP=$(awk -v c="grch38#1#$C:" '$1 == "P" && index($2, c) == 1 {print $2}' g.gfa)
[ "$(printf '%s\n' "$TP" | grep -c .)" = 1 ] || { log "$r: expected 1 GRCh38 path in g.gfa, found: $TP"; exit 1; }
log "$r: target path $TP"
log "$r: $(cat paths.log); $(grep -c '^>' paths.fa) paths on $(grep '^>' paths.fa | cut -c2- | sed 's/:[0-9]*-[0-9]*$//' | sort -u | wc -l) contigs"
[ -z "${GRAPH_ONLY:-}" ] || { log "$r: graph only (GRAPH_ONLY set), stop"; exit 0; }
step bwa_index "apptainer exec -B '$W' '$BWA' bwa-mem2 index -p paths.fa paths.fa > bwa_index.log 2>&1"
for s in $SAMPLES; do
  m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
  [ -s "$m" ] && [ -e "$u" ] || { log "$r $s: COSIGT read files missing ($m, $u)"; exit 1; }
  step "$s.bwa_gfainject" "set -o pipefail; zcat '$m' '$u' | apptainer exec -B '$W' '$BWA' bwa-mem2 mem -t 1 -p -h 10000 -c 500 paths.fa /dev/stdin 2> $s.bwa.log | apptainer exec -B '$W' '$GFI' gfainject --gfa g.gfa --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log"
  if [ ! -s "$s.gaf" ]; then : > "$s.cos.tsv"; log "$r $s: 0 GAF records (no read aligned to the region graph), NO_CALL"; continue; fi
  step "$s.project" "'$IMPG_BIN' project --gfa g.gfa --gaf $s.gaf --graph-contribution-model length-normalized --weight-queries -O $s.proj -t 1 > $s.project.log 2>&1"
  step "$s.cos" "'$IMPG_BIN' genotype cos --graph g.gfa --proj $s.proj --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --target-path '$TP' -t 1 > $s.cos.tsv 2> $s.cos.log"
  log "$r $s: $(zcat "$m" | grep -c '^>') mapped + $(zcat "$u" | grep -c '^>') kfilt reads, $(wc -l < $s.gaf) GAF records ($(stat -c %s $s.gaf) bytes), projection $(du -sb $s.proj | cut -f1) bytes, call $(grep -v '^#' $s.cos.tsv | head -1 | cut -f1-12)"
  printf '%s\t%s\t%s\t%s\n' "$r" "$s" "$(stat -c %s $s.gaf)" "$(du -sb $s.proj | cut -f1)" >> sizes.tsv
  rm -r "$s.proj"   # a directory, 2.9-7.6 GB per sample on chr20_64102394_64242253 (alignments.gaf, read-contributions.tsv, pack): kept only for the call (disk)
done
rm -f paths.fa.0123 paths.fa.amb paths.fa.ann paths.fa.bwt.2bit.64 paths.fa.pac
echo 0 > done
log "end graph path $r"
