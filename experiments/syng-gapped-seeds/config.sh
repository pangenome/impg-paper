# Shared settings for the --syng-seed-max-skip experiment (sourced by every script). Host: lambda01.
# Reuses the sequences, SYNG indexes, tiles and truth runs (impg on FastGA PAF) of experiments/syng-offset-slack (SO).
[ "$(hostname -s)" = lambda01 ] || { echo "config.sh: run on lambda01, not $(hostname -s)" >&2; exit 1; }
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
SO=$B/ci-tmp/syng-offset-slack
W=$B/ci-tmp/syng-gapped-seeds
S=$W/scripts
D=$SO/data
# impg builds: main = pangenome/impg a37c3ee; skip = local branch feat/syng-seed-max-skip (never pushed)
MAIN=a37c3ee
IMPG_MAIN=$W/build/main/target/release/impg
IMPG_SKIP=$W/build/skip/target/release/impg
WIN=${WIN:-$D/human-windows.tsv}
GAP=30000
P=${P:-16}
TS="taskset -c ${CORES:-0-63}"
export TMPDIR=$W/tmp
mkdir -p $TMPDIR
log() { echo "[$(TZ=America/Phoenix date '+%F %T %Z')] $*"; }
