# Shared settings of supp-correctness-cost, part A (yeast, lambda01). Part B (human, octopus09) is experiments/hprc-index/scripts/14-main.sh COMMIT.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/supp-correctness-cost                             # this experiment's work directory
C=a5e607ee0d05cb0e22ceec7cb3c3f7ab9089c829                    # impg: head of pull request 473, merged into main as aba9afa
SRC=$W/impg-${C:0:7}; IMPG=$SRC/target/release/impg
S=$Y/ci-tmp/syng-vs-paf-settings                              # 7,191 regions, minimap2 truth, scoring script (experiments/syng-vs-paf-settings), read only
FA=$Y/ci-tmp/sub48/input/sub48.fa                             # 48 haplotypes, read only
SPECIES=$Y/ci-tmp/sub48/input/sub48.species.tsv
PAF=$Y/ci-tmp/sub48/align/sub48/fastga/none/paf/aln/alignments.paf   # impg align default (FastGA, 1:1 filter), impg 9d150ec, read only
IDX=$W/index/fastga.paf.impg; SYNG=$W/index/sub48.syng        # indexes that 02-yeast.sh builds with this commit
CORES=64-127,192-255
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
