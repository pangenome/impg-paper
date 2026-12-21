# Shared settings of syng-missing-pairs (why SYNG misses spanning pairs on sub48, and the fix). Runs on lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235                 # yeast235 work tree on lambda01
W=$Y/ci-tmp/syng-missing-pairs                                # this experiment's work directory
S=$Y/ci-tmp/syng-vs-paf-settings                              # regions, truth, SYNG index and scoring scripts (commit 0a60bd3), read only
BASE=$Y/impg-9d150ec/target/release/impg                      # impg main 9d150ec, as in syng-vs-paf-settings
FIX=$Y/impg-syng-missing/target/release/impg                  # impg fix/syng-missing-pairs (from 9d150ec)
FA=$Y/ci-tmp/sub48/input/sub48.fa
SPECIES=$Y/ci-tmp/sub48/input/sub48.species.tsv
SYNG=$S/syng/sub48.syng
CORES=64-127
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/logs $W/runs
[ -e $W/regions ] || ln -s $S/regions $W/regions              # 05-eval.py and 09-causes.py read W/regions
