#!/usr/bin/env bash
# Defect (d): on the 9 gene regions of genotype-genes/12-input-check.sh (first 5 of each set, PAU8 in both) and their
# 9 sample GAFs (bwa-mem2 + gfainject --alt-hits 10000, read only), impg project -o pack-tsv
# --graph-contribution-model length-normalized [--weight-queries] against gafpack 0.1.3 (COSIGT's container)
# --weight-queries with and without --len-scale. With WQ=1 impg runs with --weight-queries.
# Writes per region and sample: nodes, nonzero nodes, differing nodes and max |diff| for bp and for bp / node length.
# Usage: 07-weight-queries.sh IMPG OUTDIR WQ   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; O=$2; WQ=$3; mkdir -p "$O"; GP=$CS/36af7b39399e1547e8f9d9d3f88a9754.simg
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
log "start defect (d) with $("$BIN" --version), --weight-queries=$WQ, gafpack $(apptainer exec "$GP" gafpack --version)"
printf 'label\tnodes\tbp_nonzero\tbp_differ\tbp_max_abs_diff\tlen_nonzero\tlen_differ\tlen_max_abs_diff\n' > "$O/d.tsv"
for r in complex/chrI_0_10000 complex/chrI_21423_31423 complex/chrI_154852_182382 complex/chrI_196151_211151 complex/chrII_3065_13065 \
         all/chrI_17146_27146 all/chrI_27722_37722 all/chrI_37952_47952 all/chrI_48326_58326; do
  D=$GG/graph/$r; n=${r#*/}; mkdir -p "$O/$n"
  for s in $SAMPLES; do
    P=$O/$n/$s; rc=0
    "$BIN" project --gfa "$D/g.gfa" --gaf "$D/$s.gaf" -o pack-tsv -O "$P.impg.pack.tsv" --graph-contribution-model length-normalized $( [ "$WQ" = 1 ] && echo --weight-queries ) -t 1 > "$P.impg.log" 2>&1 || rc=$?
    [ "$rc" = 0 ] || { log "$n $s: impg project exit $rc: $(tail -1 "$P.impg.log")"; printf '%s\timpg_exit_%s\n' "$n.$s" "$rc" >> "$O/d.tsv"; continue; }
    [ -s "$P.gafpack.w.txt" ] || apptainer exec -B "$GG" -B "$O" "$GP" gafpack --gfa "$D/g.gfa" --gaf "$D/$s.gaf" --weight-queries --coverage-column > "$P.gafpack.w.txt"
    [ -s "$P.gafpack.lw.txt" ] || apptainer exec -B "$GG" -B "$O" "$GP" gafpack --gfa "$D/g.gfa" --gaf "$D/$s.gaf" --len-scale --weight-queries --coverage-column > "$P.gafpack.lw.txt"
    python3 -I "$(dirname "$0")/wq_compare.py" "$D/g.gfa" "$P.impg.pack.tsv" "$P.gafpack.w.txt" "$P.gafpack.lw.txt" "$n.$s" >> "$O/d.tsv"
  done
done
log "end defect (d): $(tail -n +2 "$O/d.tsv" | wc -l) region-sample pairs, $(awk -F'\t' 'NR > 1 && NF == 8 && $4 == 0 && $7 == 0' "$O/d.tsv" | wc -l) with no differing node"
