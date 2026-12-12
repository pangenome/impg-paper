# Shared settings of the refine-syng experiment (impg refine on a SYNG index). Runs on lambda01.
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235              # yeast235 work tree on lambda01
W=$B/ci-tmp/refine-syng                                    # this experiment's work directory
MAIN=e2283cd1                                              # impg origin/main, 2026-12-11 (#404)
BASE=$W/base/target/release/impg                           # impg main
FIX=$W/fix/target/release/impg                             # impg main + feat/refine-syng
NOW=58263f5                                                # impg origin/main, 2026-12-11 (#410, refine on .syng)
MAINB=$W/main/target/release/impg                          # impg main $NOW
MERGE=$W/merge/target/release/impg                         # impg main + fix/refine-merge-homolog-axis
MERGED=06b0462                                             # impg origin/main, 2026-12-11 (#414, after #412); the first run used e05ef8f
JOINTC=6ac82b0                                             # impg origin/main, 2026-12-11 (#415, joint edge search); the first run used the branch cada6d7
SEQB=$W/seq/target/release/impg                            # impg main $MERGED: edges searched one at a time
JOINT=$W/joint/target/release/impg                         # impg main $JOINTC: edges searched jointly
SYNG=$B/syng/yeast12-cer/yeast12-cer.syng                  # SYNG index of the 7 S. cerevisiae haplotypes of yeast12
SFA=$B/input/yeast12-cer.fa                                # its sequences
FA=$B/input/yeast12.fa                                     # the 12 yeast12 haplotypes
PAF=$B/align/yeast12/fastga/none/paf/aln/alignments.paf    # FastGA all-vs-all of yeast12, PAF
IDX=$B/analysis/yeast12/index/fastga.none.paf.impg         # its impg index
CER=$B/input/yeast12-cer.contigs.txt                       # contig names of the 7 S. cerevisiae haplotypes
GAP=30000                                                  # --syng-max-chain-gap of every SYNG query of the paper (config.sh of yeast235)
D=10k                                                      # merge distance of 05-region.sh
THREADS=32
CORES=0-31
export TZ=America/Phoenix
log() { echo "[$(date -Is)] $*" >&2; }
mkdir -p $W/logs $W/out $W/tmp
