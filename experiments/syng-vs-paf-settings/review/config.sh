# Review of syng-vs-paf-settings (0a60bd3): shared paths. Reads the experiment's work directory W, writes only to R. lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/syng-vs-paf-settings                 # the reviewed experiment, read only
R=$Y/ci-tmp/syng-vs-paf-settings-review          # this review
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2   # 2.26-r1175, the experiment's truth aligner
WFMASH=/home/guarracino/.cargo/bin/wfmash                 # 6f57056
SPECIES=$Y/ci-tmp/sub48/input/sub48.species.tsv
CORES=64-127
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $R/sim $R/hap $R/aln/asm5 $R/aln/wfmash $R/truthv $R/out $R/logs
