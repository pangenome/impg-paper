# Shared paths for the TPA record-position runs on octopus09 (HPRC r2, 466 TPA)
R=/scratch/guarracino/tmp/impg-paper/hprc-index      # earlier run (05-query.sh, 04-index.sh): TPA, .tpa.idx, old index, outputs
O=$R/tpaoff                                          # this run
IMPG_BEFORE=/moosefs/guarracino/tools/impg-main-9d150ec/impg
IMPG_AFTER=/moosefs/guarracino/tools/impg-tpaoff/impg   # feat/tpa-record-offsets, built by 02-build-octopus.sh
TIME=/moosefs/guarracino/tmp/impg-paper/hprc-index/shredtools-env/bin/time   # GNU time 1.9
log() { echo "[$(date '+%F %T %Z')] $*"; }
