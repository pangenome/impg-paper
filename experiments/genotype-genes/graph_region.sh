#!/usr/bin/env bash
# Third genotyping path, one region, all 9 samples: impg from the FastGA alignment plus sequences, no SYNG.
# 1. impg query -o gfa --deterministic on the yeast12 FastGA PAF (panel contigs only, -d 200000 as COSIGT's projection).
# 2. Reads as COSIGT recruits and realigns them (COSIGT 4b345e6, same containers): reads of the sample BAM in the region
#    (samtools view -L -M, rules/samtools.smk) plus its unmapped reads kept by kfilt with the region's unique 31-mers
#    (path k-mers minus reference k-mers, rules/kfilt.smk), bwa-mem2 mem -p -h 10000 -c 500 to the path sequences of the
#    graph (rules/bwa-mem2.smk), gfainject --alt-hits 10000 onto the graph (rules/gfainject.smk). COSIGT's coordinate
#    sort and CRAM step before gfainject is left out (gfainject reads records one by one).
# 3. impg project --gfa --gaf (projection bundle), impg genotype cos --graph --proj --target-path <S288C#0 path>:0-<length>
#    (the path name holds ':start-end', so the range must be explicit), ploidy 2, genotype cos defaults otherwise.
# Every step is timed (wall s, peak RSS KiB) into steps.tsv. Writes DIR/done with 0 at the end.
# Usage: graph_region.sh SET CHR START END IMPG   (lambda01; one thread)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; C=$2; ST=$3; EN=$4; BIN=$5
r=${C}_${ST}_${EN}; D=$W/graph/$SET/$r; mkdir -p "$D"; cd "$D"
CS=$G/cosigt/cosigt_smk/.snakemake/singularity
SAM=$CS/396a7defa7848f99bccc0875e7de0d95.simg; BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg; KF=$CS/ea16c1aa0dc8e67f8909b3262ccac937.simg
MERYL_REF=$W/cosigt-runs/complex.geno.1/results/meryl/reference; UNM=$W/cosigt-runs/complex.geno.1/results/samtools/fasta
REF=$W/cosigt-inputs/ref.fa
ax() { apptainer exec -B "$W" "$@"; }
T=$D/steps.tsv; : > "$T"
step() { local n=$1 tf; shift; tf=$(mktemp -p "$D"); local rc=0; /usr/bin/time -f '%e\t%M' -o "$tf" bash -c "$*" || rc=$?; printf '%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 "$tf")" >> "$T"; rm -f "$tf"; return "$rc"; }
log "start graph path $SET $r"
step query "'$BIN' query -a '$FASTGA_PAF' -i '$W/regions/fastga.impg' -r 'S288C#0#$C:$ST-$EN' -d 200000 --subset-sequence-list '$W/regions/panel.contigs.txt' --sequence-files '$PFA' -o gfa --deterministic -O g.gfa -t 1 > query.log 2>&1"
python3 -I "$S/gfa_paths.py" g.gfa > paths.fa 2> paths.log
ref=$(grep -o "^>S288C#0#$C:[0-9]*-[0-9]*" paths.fa | head -1 | cut -c2-); [ -n "$ref" ] || { log "$r: no S288C#0 path in the graph"; exit 1; }
rlen=$(awk -v n=">$ref" '$0 == n {getline; print length($0); exit}' paths.fa)
log "$r: $(cat paths.log), reference path $ref, $rlen bp"
step bwa_index "apptainer exec -B '$W' '$BWA' bwa-mem2 index -p paths.fa paths.fa > bwa_index.log 2>&1"
step kfilt_index "apptainer exec -B '$W' '$KF' bash -c 'set -euo pipefail; rm -rf mer mer_u; meryl count k=31 threads=1 memory=4 paths.fa output mer; meryl difference mer $MERYL_REF output mer_u; meryl print mer_u > u.txt; kfilt build -k u.txt -K 31 -o kfilt.idx; rm -rf mer mer_u u.txt' > kfilt_index.log 2>&1"
printf '%s\t%s\t%s\n' "$C" "$ST" "$EN" > region.bed
for s in $SAMPLES; do
  step "$s.reads" "apptainer exec -B '$W' '$SAM' bash -c 'set -euo pipefail; samtools view -T $REF -L region.bed -M -b $W/cosigt-inputs/bam/$s.bam | samtools sort -n -T $s.tmp - | samtools fasta - 2>/dev/null | gzip > $s.mapped.fa.gz' && \
    if [ -z \"\$(zcat $UNM/$s/unmapped.fasta.gz | head -c 1)\" ]; then printf '' | gzip > $s.unmapped.fa.gz; else apptainer exec -B '$W' '$KF' kfilt filter -I $UNM/$s/unmapped.fasta.gz -o $s.unmapped.fa.gz -f fasta -z -i kfilt.idx -n 1 -m 0 -t 1; fi > $s.reads.log 2>&1"
  step "$s.bwa_gfainject" "set -o pipefail; zcat $s.mapped.fa.gz $s.unmapped.fa.gz | apptainer exec -B '$W' '$BWA' bwa-mem2 mem -t 1 -p -h 10000 -c 500 paths.fa /dev/stdin 2> $s.bwa.log | apptainer exec -B '$W' '$GFI' gfainject --gfa g.gfa --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log"
  if [ ! -s "$s.gaf" ]; then : > "$s.cos.tsv"; log "$r $s: 0 GAF records (no read aligned to the region graph), NO_CALL"; continue; fi
  step "$s.project" "'$BIN' project --gfa g.gfa --gaf $s.gaf -O $s.proj -t 1 > $s.project.log 2>&1"
  step "$s.cos" "'$BIN' genotype cos --graph g.gfa --proj $s.proj --target-path '$ref:0-$rlen' --ploidy 2 --top-n 1 -t 1 > $s.cos.tsv 2> $s.cos.log"
  log "$r $s: $(zcat $s.mapped.fa.gz | grep -c '^>') mapped + $(zcat $s.unmapped.fa.gz | grep -c '^>') unmapped reads, $(wc -l < $s.gaf) GAF records, call $(grep -v '^#' $s.cos.tsv | head -1 | cut -f1-12)"
done
echo 0 > done
log "end graph path $SET $r"
