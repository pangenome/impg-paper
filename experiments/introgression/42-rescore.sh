#!/bin/bash
# Rebuild both marker truths (D'Angiolo markers and strict markers) and rescore every untangle set on them:
# 31-pertruth.sh, 39-strict.sh, 32-strain-compare.py, 35-runs-grid.sh + 36-runs-summary.py per truth, 33-runscore.py on the union-2 kept
# segments, 34-run-missed.py for the baseline and the best single configuration, 40-run-identity.py.
# Usage: 42-rescore.sh
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt; P=$O/panels/ctl
log "start: rescore"
$S/31-pertruth.sh
$S/39-strict.sh
sets=""
for u in w1k_id80 w1k w2k w500 w250 w100; do sets="$sets $u=$O/untangle/ctl/$u/untangle"; done
for v in hs hs11; do for u in w1k w500 w250 w100; do sets="$sets ${v}_$u=$O/detect/$v/untangle/ctl/$u/untangle"; done; done
for u in w1k w500 w250 w100; do sets="$sets nofilter_$u=$O/detect/nofilter/untangle/ctl/$u/untangle"; done
for t in pertruth pertruth_strict; do
  T_=$O/$t
  $PY -I $S/32-strain-compare.py $T_/runs.tsv $S/dangiolo2020_figS1a_perstrain.tsv $S/alpechin_dangiolo2020_table3.tsv $P/ctl.fa.fai $T_ \
    best_bp=$O/detect/missed/best_bp/kept.tsv 2> $T_/strain_compare.log
  rm -rf $O/runs/rgrid_$t
  RUNS=$T_/runs.tsv $S/35-runs-grid.sh $O/runs/rgrid_$t $sets
  $PY -I $S/36-runs-summary.py $O/runs/rgrid_$t $O/runs/rsummary_$t > $O/runs/rsummary_$t.txt
  for n in hs_w100 w100 nofilter_w100 hs_w250 hs_w500 hs_w1k; do
    $PY -I $S/33-runscore.py $T_/runs.tsv $P/ctl.fa.fai $T_/$n.missed.tsv $O/runs/union2/$n.kept.tsv > $T_/$n.score.tsv 2>> $T_/score.log
  done
  $PY -I $S/33-runscore.py $T_/runs.tsv $P/ctl.fa.fai $T_/baseline.missed.tsv $O/runs/check/kept.tsv > $T_/baseline.score.tsv 2>> $T_/score.log
  $PY -I $S/33-runscore.py $T_/runs.tsv $P/ctl.fa.fai $T_/union2.missed.tsv $O/runs/union2/{hs_w100,hs_w250,hs_w500,hs_w1k,w100,nofilter_w100}.kept.tsv > $T_/union2.score.tsv 2>> $T_/score.log
  $PY -I $S/34-run-missed.py $T_/baseline.missed.tsv $O/untangle/ctl/w1k_id80/untangle $P/ctl.species.tsv $S/clades.tsv $P/ctl.fa.fai $P/aln/alignments.paf \
    clade identity k5 none 0.2 1000 > $T_/baseline.causes.tsv 2> $T_/baseline.causes.log
  $PY -I $S/34-run-missed.py $T_/union2.missed.tsv $O/detect/hs/untangle/ctl/w100/untangle $P/ctl.species.tsv $S/clades.tsv $P/ctl.fa.fai $O/detect/hs/aln/alignments.paf \
    clade identity k5 none 0.2 100 > $T_/union2.causes.tsv 2> $T_/union2.causes.log
  $PY -I $S/40-run-identity.py $T_/runs.tsv $O/detect/hs/untangle/ctl/w100/untangle $P/ctl.species.tsv $S/clades.tsv $T_/identity.tsv 2> $T_/identity.log
done
log "end"
