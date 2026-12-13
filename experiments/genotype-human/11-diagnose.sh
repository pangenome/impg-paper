#!/usr/bin/env bash
# Diagnosis of one region and sample, for the regions where impg and COSIGT disagree (chosen by 12-diagnose.py from the
# scores, never re-run on others). Reproduces the graph path's evidence and ranks every haplotype pair, so the failing step
# can be named:
#   graph path: bwa-mem2 index of the region graph's path sequences, the same reads aligned and injected as in
#   05-graph-region.sh (the GAFs were deleted for disk), impg project (same options), impg genotype cos with every pair
#   (--top-n 100000 --candidate-top-k 0); counts of reads, aligned reads, GAF records.
#   SYNG path: impg genotype-infer of this region alone with every pair (--top-n 100000 --candidate-top-k 0), old and
#   default candidate rules, on the chromosome's SYNG index and read alignment (06-syng.sh outputs kept for this).
# Outputs in diag/REGION/SAMPLE/: graph.all.tsv, syng.old.all.tsv, syng.default.all.tsv, counts.tsv.
# Usage: 11-diagnose.sh CHR START END SAMPLE
set -euxo pipefail
source "$(dirname "$0")/config.sh"
C=$1; ST=$2; EN=$3; s=$4; r=${C}_${ST}_${EN}
R=$W/cosigt-run/results; G=$W/graph/$r; D=$W/diag/$r/$s; mkdir -p "$D"; cd "$D"
BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg
[ -s "$G/done" ] || { log "$r: graph path not finished"; exit 1; }
TP=$(awk -v c="grch38#1#$C:" '$1 == "P" && index($2, c) == 1 {print $2}' "$G/g.gfa")
m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
log "diagnose $r $s: graph $G, target path $TP"
if [ ! -s gaf.done ] || [ ! -s reads.gaf ]; then
  ln -sfn "$G/paths.fa" paths.fa
  apptainer exec -B "$W" "$BWA" bwa-mem2 index -p paths.fa paths.fa > bwa_index.log 2>&1
  zcat "$m" "$u" | apptainer exec -B "$W" "$BWA" bwa-mem2 mem -t 1 -p -h 10000 -c 500 paths.fa /dev/stdin 2> bwa.log > reads.sam
  apptainer exec -B "$W" "$GFI" gfainject --gfa "$G/g.gfa" --sam reads.sam --alt-hits 10000 > reads.gaf 2> gfainject.log
  echo 0 > gaf.done
fi
nr=$(zcat "$m" "$u" | grep -c '^>'); na=$(samtools view -c -F 0x904 reads.sam); ng=$(wc -l < reads.gaf); nq=$(cut -f1 reads.gaf | sort -u | wc -l)
printf 'reads\tprimary_aligned\tgaf_records\tgaf_reads\n%s\t%s\t%s\t%s\n' "$nr" "$na" "$ng" "$nq" > counts.tsv
log "$r $s: $nr reads, $na primary records aligned to the graph paths, $ng GAF records for $nq reads"
"$IMPG_BIN" project --gfa "$G/g.gfa" --gaf reads.gaf --graph-contribution-model length-normalized --weight-queries -O proj -t 1 > project.log 2>&1
"$IMPG_BIN" genotype cos --graph "$G/g.gfa" --proj proj --ploidy 2 --top-n 100000 --candidate-top-k 0 --graph-contribution-model length-normalized --target-path "$TP" -t 1 > graph.all.tsv 2> graph.all.log
rm -r proj reads.sam reads.gaf paths.fa.0123 paths.fa.amb paths.fa.ann paths.fa.bwt.2bit.64 paths.fa.pac
Y=$W/syng/$C
printf 'grch38#1#%s\t%s\t%s\t%s\n' "$C" "$ST" "$EN" "$r" > target.bed
for rule in old default; do
  opt=""; [ $rule = old ] && opt="--min-span-fraction 0.8 --min-anchor-ratio 0"
  "$IMPG_BIN" genotype-infer -a "$Y/panel" -p "$Y/$s.pack" --gaf "$Y/$s.gaf" --target-bed target.bed --ploidy 2 --stitch none $opt \
    --top-n 100000 --candidate-top-k 0 --sequence-files "$PART/$C.fa.gz" "$Y/grch38.fa.gz" -t 1 -O "syng.$rule.all.tsv" > "syng.$rule.all.log" 2>&1
done
log "end diagnose $r $s: $(grep -vc '^#' graph.all.tsv) graph pairs, $(grep -vc '^#' syng.old.all.tsv) SYNG old pairs, $(grep -vc '^#' syng.default.all.tsv) SYNG default pairs"
