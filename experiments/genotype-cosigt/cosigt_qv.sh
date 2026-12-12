#!/usr/bin/env bash
# COSIGT-defined QV (cosigt_qv.py) for several tools on the same regions and samples.
# 1. each truth graph region is oriented and spelled with COSIGT's own commands (benchmark.smk:49-58) in COSIGT's odgi
#    container; 2. cosigt_qv.py prepare; 3. COSIGT's compute_qv (container davidebolo1993/edlib:1.2.7, /opt/compute_qv) on
#    every distinct (pred, true) pair; 4. cosigt_qv.py assemble.
# GENO_RESULTS: comma-separated COSIGT results directories (genotyping graphs); TRUTH_RUNS: comma-separated run names under
# cosigt-runs/ (truth graphs, 11-cosigt-truth.sh); TOOL=PATTERN: an impg mosaic path with SAMPLE in place of the sample, or
# cosigt:RESULTS_DIR[,RESULTS_DIR...].
# Usage: cosigt_qv.sh OUT_DIR REGIONS.bed GENO_RESULTS TRUTH_RUNS TOOL=PATTERN...   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
OUT=$1; BED=$2; GENO=$3; TRUTH=$4; shift 4
G=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
ODGI=$G/cosigt/cosigt_smk/.snakemake/singularity/0e337caa17af96219156ee4b1ba6847f.simg   # docker://pangenome/odgi:1753347183
EDLIB=$G/containers/edlib_1.2.7.sif   # docker://davidebolo1993/edlib:1.2.7
mkdir -p "$OUT/flipped"
log "start COSIGT-defined QV: regions $BED, genotyping results $GENO, truth runs $TRUTH, tools $*, out $OUT"
cut -f1-3 "$BED" | while IFS=$'\t' read -r c s e; do
  r=${c}_${s}_${e}; og=""
  for t in ${TRUTH//,/ }; do [ ! -s "$G/cosigt-runs/$t/results/pggb/$c/$r/$r.og" ] || og="$og $G/cosigt-runs/$t/results/pggb/$c/$r/$r.og"; done
  og=${og# }
  if [ -z "$og" ]; then log "$r: no truth graph"; continue; fi
  [ "${og// /}" = "$og" ] || { log "$r: truth graph in more than one run: $og"; exit 1; }
  [ -s "$OUT/flipped/$r.flipped.fasta" ] && continue
  apptainer exec -B "$G" "$ODGI" bash -c "set -euo pipefail; odgi paths -i '$og' -L | grep 'S288C#0#' > '$OUT/flipped/$r.ref_path.txt'; odgi flip -i '$og' -o - --ref-flips '$OUT/flipped/$r.ref_path.txt' | odgi paths -i - -f | sed 's/_inv\$//g' > '$OUT/flipped/$r.flipped.fasta.tmp'"
  mv "$OUT/flipped/$r.flipped.fasta.tmp" "$OUT/flipped/$r.flipped.fasta"
done
log "flipped FASTAs: $(ls "$OUT"/flipped/*.flipped.fasta | wc -l)"
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  for tp in "$@"; do p=${tp#*=}; spec+="${tp%%=*}=$s=${p//SAMPLE/$s} "; done
done
timed "$OUT/steps.tsv" prepare python3 -I "$G/scripts/cosigt_qv.py" prepare "$OUT/flipped" "$GENO" "$BED" "$ROOT/input/yeast12-cer.fa" "$OUT" $spec
timed "$OUT/steps.tsv" compute_qv apptainer exec -B "$G" "$EDLIB" bash -c "set -euo pipefail; xargs -P 32 -L 1 sh -c 'q=\$(/opt/compute_qv \"\$0\" \"\$1\"); printf \"%s\t%s\t%s\n\" \"\$0\" \"\$1\" \"\$q\"' < '$OUT/pairs.tsv' > '$OUT/qv.tsv'"
[ "$(wc -l < "$OUT/qv.tsv")" = "$(wc -l < "$OUT/pairs.tsv")" ] || { log "qv.tsv has $(wc -l < "$OUT/qv.tsv") rows for $(wc -l < "$OUT/pairs.tsv") pairs"; exit 1; }
timed "$OUT/steps.tsv" assemble python3 -I "$G/scripts/cosigt_qv.py" assemble "$OUT"
log "end COSIGT-defined QV"
