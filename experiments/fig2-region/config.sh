# Shared settings for the Figure 2 region screen (sourced by every script).
# lambda01: impg refine fix tests on yeast7 (05, 06, 04 before/after). octopus01: region screen on yeast11.
case $(hostname -s) in
  lambda01)
    ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
    W=$ROOT/ci-tmp/fig2-region
    DEPS=$ROOT/deps/prefix
    FA=$ROOT/input/yeast7.fa
    PAF=$ROOT/align/yeast7/fastga/none/paf/aln/alignments.paf
    ;;
  octopus01)
    W=/tmp/impg-paper/fig2-region
    DEPS=$W/deps/prefix
    FA=$W/input/yeast11.fa
    PAF=$W/input/yeast11.fastga.paf
    ;;
  *)
    echo "config.sh: unknown host $(hostname -s)" >&2
    exit 1
    ;;
esac
SGD=$W/sgd
TS="taskset -c 0-31"
T=32
export TMPDIR=$W/tmp
mkdir -p $W $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
# impg binary and the clean source tree it was built from (override both from the environment).
IMPG_SRC=${IMPG_SRC:-$W/impg-main}
IMPG=${IMPG:-$W/target-main/release/impg}
impg_commit() {
  git -C $IMPG_SRC diff --quiet HEAD || { echo "impg source $IMPG_SRC has uncommitted changes" >&2; return 1; }
  git -C $IMPG_SRC rev-parse HEAD
}
