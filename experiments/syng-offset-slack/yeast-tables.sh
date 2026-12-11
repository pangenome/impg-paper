#!/usr/bin/env bash
# Yeast tables from the runs of 02-runs.sh; truth = y_paf (impg on the 2026-12-10 FastGA PAF). -> $W/tables/{yeast-cer,yeast11}.sweep.tsv, yeast.paf_vs_tpa.tsv, diag_*.tsv
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start yeast-tables"
python3 $S/score.py $WIN $D/yeast11.fa.fai $S/yeast11-cer.groups y_paf $W/tables/yeast-cer.sweep.tsv $W/out main_cer $(for n in $SLACKS; do echo cer_N$n; done) y_paf y_tpa
python3 $S/score.py $WIN $D/yeast11.fa.fai $S/yeast11.groups y_paf $W/tables/yeast11.sweep.tsv $W/out main_sp $(for n in $SLACKS; do echo sp_N$n; done) y_paf y_tpa
python3 $S/compare.py $WIN $W/out y_paf y_tpa $W/tables/yeast.paf_vs_tpa.tsv 10
python3 $S/diag.py $WIN $W/out/diag $S/yeast11-diag.groups $W/tables
log "end yeast-tables"
