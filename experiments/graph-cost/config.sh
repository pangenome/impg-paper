# Shared settings of experiments/graph-cost (sourced by every script; lambda01).
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # ROOT, log, timed, TZ=America/Phoenix
GH=$ROOT/ci-tmp/genotype-human                    # read only: inputs and runs of experiments/genotype-human
F=/moosefs/guarracino/impg-paper/genotype-human-full
GC=$ROOT/ci-tmp/graph-cost                        # work directory of this experiment
PART=$GH/partitions
CORES=64-87                                       # 24 idle cores of NUMA node 1 (cores 0-63 were 100% busy on 2026-12-18)
T=24                                              # threads, as COSIGT's pggb_construct
PGGB_SIF=$GH/cosigt/cosigt_smk/.snakemake/singularity/31c0f2aadef9399988ce21106c75d8a8.simg   # docker://ghcr.io/pangenome/pggb:20250423145743e25486
IMPG_REV=${IMPG_REV:-main-unchop}                 # origin/main merged with origin/fix/unchop-after-gfaffix (impg #446)
IMPG=$GC/impg-target/release/impg
REGIONS="chr16_70701860_71230722 chr2_950849_1367613 chr17_1003102_1229887 chr5_69415065_69446808 chr1_161649046_161681047 chr22_42617768_42649919"
mkdir -p "$GC"
