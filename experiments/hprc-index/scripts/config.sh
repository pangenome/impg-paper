# Shared paths for the HPRC r2 index experiment (octopus07)
R=/scratch/guarracino/tmp/impg-paper/hprc-index  # octopus09 (octopus07 got loaded by other jobs on 2026-12-21)
ENV=/moosefs/guarracino/tmp/impg-paper/hprc-index/shredtools-env  # /scratch is noexec on octopus07
IMPG=/moosefs/guarracino/tools/impg-main-9d150ec/impg
TPA_DIR=/moosefs/guarracino/HPRCv2/tpas
PAF_DIR=/moosefs/guarracino/tracepoints/hprcv2-25k-pafs
FA_DIR=/moosefs/pangenomes/HPRCv2
S3=https://genome-idx.s3.amazonaws.com/mumemto/hprc
BUMBL=hprcv2_enhanced_merged
TIME=$ENV/bin/time
log() { echo "[$(date '+%F %T %Z')] $*"; }
