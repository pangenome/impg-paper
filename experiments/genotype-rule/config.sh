# Shared settings of experiments/genotype-rule (sourced by every script; lambda01).
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-genes/scripts/config.sh   # genotype-genes settings (W, K, PFA, SAMPLES, truth_of; read only)
GG=$W                                          # genotype-genes work directory: read only
R=$ROOT/ci-tmp/genotype-rule                   # work directory of this experiment
RS=$R/scripts                                  # copy of experiments/genotype-rule
CORES=${CORES:-240-255}                        # idle cores of lambda01 (COSIGT shards of genotype-genes use the others)
mkdir -p "$R"
