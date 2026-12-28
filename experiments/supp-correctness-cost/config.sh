# Shared settings of supp-correctness-cost, part A (yeast, lambda01). Part B (human, octopus02) is experiments/hprc-index/scripts/14-main.sh COMMIT NAME.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/d25k/regions                                      # this experiment's work directory
C=323d95723a24901c68ee74b5aafd586e3d4e4c96                    # impg main, 2026-12-28. The FastGA runs come from 71b79f3 (2026-12-27): between the two only the chains on a SYNG index changed
SRC=$Y/ci-tmp/chaingap/impg; IMPG=$SRC/target/release/impg
S=$Y/ci-tmp/syng-vs-paf-settings                              # 7,191 regions, minimap2 truth, scoring script (experiments/syng-vs-paf-settings), read only
FA=$Y/ci-tmp/sub48/input/sub48.fa                             # 48 haplotypes, read only
SPECIES=$Y/ci-tmp/sub48/input/sub48.species.tsv
# FastGA alignments: paf is the default of impg align (1:1 filter, then scaffold filter, impg 9d150ec, read only). The others are copies of experiments/sub48/ty (impg e6a5f90): no filter, only the 1:1 filter, only the scaffold filter.
declare -A PAFS=([paf]=$Y/ci-tmp/sub48/align/sub48/fastga/none/paf/aln/alignments.paf [paf.raw]=$W/paf/raw/alignments.paf [paf.only1to1]=$W/paf/only1to1/alignments.paf [paf.onlyscaffold]=$W/paf/onlyscaffold/alignments.paf)
SYNG=$W/index/sub48.syng                                      # 02-yeast.sh builds it and $W/index/SET.impg with this commit
CORES=64-127,192-255
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
