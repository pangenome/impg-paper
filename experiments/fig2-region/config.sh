# Shared paths for the Figure 2 region screen on lambda01 (sourced by every script).
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$ROOT/ci-tmp/fig2-region
FA=$ROOT/input/yeast7.fa
PAF=$ROOT/align/yeast7/fastga/none/paf/aln/alignments.paf
IMPG=$ROOT/impg-611b7d7/target/release/impg
SGD=$W/sgd
TS="taskset -c 0-31"
T=32
export TMPDIR=$W/tmp
mkdir -p $W $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
