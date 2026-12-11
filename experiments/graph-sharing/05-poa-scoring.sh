#!/usr/bin/env bash
# Does `impg graph` (default pggb engine) use --poa-scoring? Build from the PGGB -p 75 PAF with PGGB's smoothxg POA
# scores (1,4,6,2,26,1, pggb.p75 params.yml) and compare with the default build (impg.paf.pggb_p75.gfa, 5,4,6,2,24,1).
# Identical GFAs mean the option is ignored. Usage: 05-poa-scoring.sh   (on lambda01, after 01-build.sh)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=$ROOT/ci-tmp/sharing; T=$W/steps.tsv; n=impg.paf.pggb_p75.poa1
timed "$T" "$n" "$IMPG" graph --sequence-files "$W/chrV.fa" --deterministic -t 16 --temp-dir "$W/tmp" -a "$W/paf/pggb.p75.paf" \
  --poa-scoring 1,4,6,2,26,1 -g "$W/gfa/$n.gfa" > "$W/log/$n.log" 2>&1
md5sum "$W/gfa/impg.paf.pggb_p75.gfa" "$W/gfa/$n.gfa" >&2
if cmp -s "$W/gfa/impg.paf.pggb_p75.gfa" "$W/gfa/$n.gfa"; then log "identical: --poa-scoring has no effect on impg graph (pggb engine)"; else log "different: --poa-scoring is used"; fi
