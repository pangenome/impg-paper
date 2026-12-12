#!/bin/bash
# New impg align default (impg 6546e0a: FastGA -H -f2, 1:1) against the paper setting hs11 -w 100 (user 2026-12-11): variants def and def_f10 of
# 25-detect-align.sh (untangle -w 100 only, no grid: 41-variant-runs.sh of wfmash70 writes the shared grids at the same time), then the hs11 -w 100 call rule (clade identity k5 identity:0.9 0.2 5 kb 0) on each at -w 100,
# scored on both truths (33-runscore.py), and the runs found by one and missed by the other (46-run-diff.py).
# Usage: 45-default-check.sh VARIANT...   (def def_f10; also any variant with an untangle -w 100, such as wfmash70)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt; F=$O/runs/final; P=$O/panels/ctl
CFG=clade,identity,k5,identity:0.9,0.2,5000,0
log "start: default check, rule $CFG"
for v in "$@"; do
  [ -s $O/detect/$v/untangle/ctl/w100/untangle/CPG_1a-0.time ] || $S/25-detect-align.sh $v w100
  rm -f $F/${v}_w100.kept.tsv
  $S/38-union.sh $F ${v}_w100=$O/detect/$v/untangle/ctl/w100/untangle=$CFG
  for t in pertruth pertruth_strict; do
    $PY -I $S/33-runscore.py $O/$t/runs.tsv $P/ctl.fa.fai $F/${v}_w100.$t.missed.tsv $F/${v}_w100.kept.tsv > $F/${v}_w100.$t.score.tsv 2>> $F/score.log
    $PY -I $S/46-run-diff.py $O/$t/runs.tsv $F/hs11_w100.$t.missed.tsv $F/${v}_w100.$t.missed.tsv $O/$t/identity.tsv > $F/${v}_w100.$t.diff.tsv 2> $F/${v}_w100.$t.diff.log
  done
  grep -E 'Elapsed|Maximum resident|Exit status' $O/detect/$v/align.time >&2
  log "$v: PAF $(wc -l < $O/detect/$v/aln/alignments.paf) records"
done
log "end"
