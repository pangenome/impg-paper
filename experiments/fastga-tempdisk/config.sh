# Settings of the fastga-tempdisk experiment (sourced on lambda01): inputs, impg build, cores, threads, watchdog limit.
set -euxo pipefail
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$ROOT/ci-tmp/fastga-tempdisk
SRC=$ROOT/input/scrap135-outgroups.fa; SPECIES=$ROOT/input/scrap135-outgroups.species.tsv
IMPG_DIR=$ROOT/impg-9d150ec; IMPG=$IMPG_DIR/target/release/impg; IMPG_SHA=9d150ec
N=48; CPUS=64-95; MEMNODE=1; THREADS=32; MOUNT=/mnt/nvme3n1; MIN_FREE_GB=200
export TZ=Europe/Rome MALLOC_ARENA_MAX=8
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
