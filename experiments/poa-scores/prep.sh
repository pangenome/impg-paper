#!/usr/bin/env bash
# Inputs of run.sh for one chromosome in $R/CHR/in, and a frozen copy of experiments/indel-concordance in $R/ic.
# chrV: links to the inputs of the indel-concordance experiment (yeast12nd FASTA, FastGA PAF of 06-gap-source.sh,
# PGGB 0.7.2 -p 75 graph and vg deconstruct VCF). Other CHR (holdout): contigs CHR and CHR_N of yeast12nd from lambda01,
# FastGA PAF with impg 14b4840 align (as 06-gap-source.sh), PGGB -p 75 -n NHAP -V S288C (as yeast235/06-graph.sh).
# Usage: prep.sh CHR [THREADS]   (on octopus02; the frozen copy comes from rsync of git archive, see README)
set -euxo pipefail
export TZ=MST7
CHR=$1; T=${2:-24}
D=/scratch/guarracino/tmp/impg-paper/indels; R=$D/poa-scores; I=$R/$CHR/in
export PATH=$D/bin/impg14:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
[ -s "$R/ic/COMMIT" ] || { log "missing frozen scripts $R/ic"; exit 1; }
mkdir -p "$I"; cd "$I"
log "start prep.sh: $CHR, threads $T, $(impg --version), pggb $(command -v pggb)"
if [ "$CHR" = chrV ]; then
  for s in '' .fai .gzi; do ln -sf "$D/in/chrV.fa.gz$s" "chrV.fa.gz$s"; done
  ln -sf "$D/gap/aln/alignments.paf" aln.paf
  ln -sf "$D"/in/chrV.fa.gz.*.smooth.final.gfa pggb.final.gfa
  ln -sf "$D"/in/chrV.fa.gz.*.smooth.final.S288C.vcf pggb.final.S288C.vcf
else
  F=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast12.fa
  rsync -a lambda01:$F lambda01:$F.fai "$R/"
  grep -P "#$CHR(_\d+)?\t" "$R/yeast12.fa.fai" | cut -f1 > contigs.txt
  samtools faidx "$R/yeast12.fa" -r contigs.txt | bgzip -@ 8 > "$CHR.fa.gz"; samtools faidx "$CHR.fa.gz"
  NHAP=$(cut -d'#' -f1,2 contigs.txt | sort -u | wc -l)
  log "$CHR: $(wc -l < contigs.txt) contigs of $NHAP haplotypes, $(awk '{s += $2} END {print s}' "$CHR.fa.gz.fai") bp"
  rm -rf aln; impg align --sequence-files "$CHR.fa.gz" --format paf -o aln --temp-dir "$I" -t "$T" > align.log 2>&1
  ln -sf aln/alignments.paf aln.paf
  log "FastGA PAF: $(wc -l < aln.paf) records"
  rm -rf pggb pggb-tmp
  pggb -i "$CHR.fa.gz" -o pggb -n "$NHAP" -p 75 -t "$T" -V S288C -D "$I/pggb-tmp" > pggb.log 2>&1
  ln -sf pggb/*.final.gfa pggb.final.gfa; ln -sf pggb/*.final.S288C.vcf pggb.final.S288C.vcf
  grep -h 'poa-params\|run_global_poa\|version' pggb/*.params.yml >&2
fi
ls -la "$I" >&2
log "end prep.sh"
