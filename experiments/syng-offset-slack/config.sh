# Shared settings for the --syng-seed-offset-slack experiment (sourced by every script). Host: lambda01.
[ "$(hostname -s)" = lambda01 ] || { echo "config.sh: run on lambda01, not $(hostname -s)" >&2; exit 1; }
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$B/ci-tmp/syng-offset-slack
S=$W/scripts
D=$W/data
# impg builds: main = pangenome/impg 600729c; feat = local branch feat/syng-seed-offset-slack; diag = feat + a local diagnostic commit (never pushed)
MAIN=600729cc2d378ef725bb979d17826d228f69cf32
IMPG_MAIN=$W/build/main/target/release/impg
IMPG_FEAT=$W/build/feat/target/release/impg
IMPG_DIAG=$W/build/diag/target/release/impg
WIN=${WIN:-$D/windows.tsv}   # human runs set WIN=$D/human-windows.tsv
SLACKS="0 1 2 4 8"
GAP=30000
P=${P:-16}
TS="taskset -c ${CORES:-0-63}"   # h04-parallel.sh gives each concurrent run its own CORES range
export TMPDIR=$W/tmp
mkdir -p $TMPDIR
log() { echo "[$(TZ=America/Phoenix date '+%F %T %Z')] $*"; }
