# Shared settings of syng-vs-paf-settings (SYNG and PAF query settings against a minimap2 truth, sub48). Runs on lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235                 # yeast235 work tree on lambda01
W=$Y/ci-tmp/syng-vs-paf-settings                              # this experiment's work directory
SHA=9d150ec                                                   # impg origin/main, 2026-12-21
IMPG=$Y/impg-$SHA/target/release/impg
FA=$Y/ci-tmp/sub48/input/sub48.fa                             # 48 haplotypes (experiments/fastga-tempdisk/00-subset.sh), read only
PAF=$Y/ci-tmp/sub48/align/sub48/fastga/none/paf/aln/alignments.paf   # impg align default (FastGA -H -f2 + 1:1), sub48 agent, read only
IDX=$Y/ci-tmp/sub48/analysis/sub48/index/fastga.none.paf.impg       # its impg index, sub48 agent, read only
SYNG=$W/syng/sub48.syng                                       # SYNG index of the 48 haplotypes, built here
SGD=$Y/ref/sgd/saccharomyces_cerevisiae.gff.gz                # SGD R64 genes and chromosomes
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2       # minimap2 2.26-r1175, the truth aligner
REF=S288C#0
CORES=64-127
T=32
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/logs $W/syng $W/hap $W/truth $W/regions $W/runs
