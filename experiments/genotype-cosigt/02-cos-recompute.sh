#!/usr/bin/env bash
# Diagnostic for the flat yeast12 genotyping accuracy: dump impg's per-window cosine evidence (impg genotype cos
# --emit-report, same index, pack and window as genotype-infer), recompute the diploid call with cos_recompute.py in four
# modes (raw, rep, anc, rep_anc) and score every mode with genotype_score.py. impg code is not changed.
# Usage: 02-cos-recompute.sh   (lambda01, cores 0-31)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check
S=$W/scripts
Y=$ROOT/analysis/yeast12/genotype
PANEL=$ROOT/syng/yeast12-cer/yeast12-cer.syng
O=$W/recompute
mkdir -p "$O"
log "start cos recompute: impg $IMPG, panel $PANEL"
declare -A PACK MOS TRUE
for d in 2 5 10 30; do PACK[sim.$d]=$Y/sim.$d.pack; MOS[sim.$d]=$Y/sim.$d.mosaic.tsv; TRUE[sim.$d]="BBF#1,BBF#2"; done
PACK[sra.AIS]=$Y/sra.AIS.pack; MOS[sra.AIS]=$Y/sra.AIS.mosaic.tsv; TRUE[sra.AIS]="AIS#1,AIS#2"
for d in 10 30; do
  PACK[pos.AIS.$d]=$W/posctl/pos.AIS.$d.pack; MOS[pos.AIS.$d]=$W/posctl/pos.AIS.$d.mosaic.tsv; TRUE[pos.AIS.$d]="AIS#1,AIS#2"
  PACK[pos.S288C.$d]=$W/posctl/pos.S288C.$d.pack; MOS[pos.S288C.$d]=$W/posctl/pos.S288C.$d.mosaic.tsv; TRUE[pos.S288C.$d]="S288C#0,S288C#0"
done
spec=""
for s in sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30; do
  mkdir -p "$O/$s/reports"
  grep -v '^#' "${MOS[$s]}" | cut -f2-5 | sort -u > "$O/$s/windows.tsv"
  log "$s: $(wc -l < "$O/$s/windows.tsv") windows from ${MOS[$s]}, pack ${PACK[$s]}"
  cut -f2-4 "$O/$s/windows.tsv" | xargs -P 32 -L 1 bash -c '"$0" genotype cos -a "$1" -p "$2" -r "$4:$5-$6" --ploidy 2 --top-n 1 --emit-report "$3/$4_$5_$6.tsv" -t 1 > /dev/null 2> "$3/$4_$5_$6.log" || { echo "genotype cos $4:$5-$6 exit $?: $(tail -2 "$3/$4_$5_$6.log")" >&2; grep -q "zero coverage" "$3/$4_$5_$6.log"; }' "$IMPG" "$PANEL" "${PACK[$s]}" "$O/$s/reports"
  python3 -I "$S/cos_recompute.py" "$O/$s/windows.tsv" "$O/$s/reports" "$O/$s/$s" 2> "$O/$s/recompute.log"; cat "$O/$s/recompute.log" | tail -1 >&2
  for m in raw rep anc rep_anc; do spec+="$s.$m=$O/$s/$s.$m.mosaic.tsv=${TRUE[$s]} "; done
done
python3 -I "$S/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/score" "$spec" > "$O/score.log" 2>&1
column -t "$O/score/summary.tsv" >&2
log "end cos recompute"
