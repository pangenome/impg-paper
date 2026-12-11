#!/usr/bin/env bash
# After pangenome/impg#401 (--poa-scoring reaches the pggb engine): impg graph from the PGGB -p 75 PAF with impg's
# default POA scores (5,4,6,2,24,1) and with PGGB's (1,4,6,2,26,1), then gfa_check. Usage: 06-poa-scoring-fixed.sh IMPG
# (on lambda01, after 01-build.sh; IMPG = binary built with the fix)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
IMPG=$1; W=$ROOT/ci-tmp/sharing; T=$W/steps.tsv
log "impg $IMPG: $("$IMPG" --version)"
for s in 5,4,6,2,24,1 1,4,6,2,26,1; do
  n=impgfix.paf.pggb_p75.poa_${s//,/_}
  timed "$T" "$n" "$IMPG" graph --sequence-files "$W/chrV.fa" --deterministic -t 16 --temp-dir "$W/tmp" -a "$W/paf/pggb.p75.paf" \
    --poa-scoring "$s" -g "$W/gfa/$n.gfa" > "$W/log/$n.log" 2>&1
  python3 -I "$ROOT/scripts/gfa_check.py" "$W/gfa/$n.gfa" "$W/chrV.fa" > "$W/$n.gfa_check.tsv" 2> "$W/log/$n.gfa_check.log"
  cat "$W/$n.gfa_check.tsv" >&2
done
md5sum "$W"/gfa/impgfix.paf.pggb_p75.poa_*.gfa "$W/gfa/impg.paf.pggb_p75.gfa" >&2
