# Shared settings of the syng-commands experiment (untangle, depth, similarity on a SYNG index). Runs on lambda01.
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235              # yeast235 work tree on lambda01
W=$B/ci-tmp/syng-commands                                  # this experiment's work directory
MAIN=8590983                                               # impg origin/main the changed-file test diffs against (2026-12-12, #424)
SYNG=$B/syng/yeast12-cer/yeast12-cer.syng                  # SYNG index of the 7 S. cerevisiae haplotypes of yeast12
SFA=$B/input/yeast12-cer.fa                                # its sequences
PAF=$B/align/yeast12/fastga/none/paf/aln/alignments.paf    # FastGA all-vs-all of yeast12, PAF
CER=$B/input/yeast12-cer.contigs.txt                       # contig names of the 7 S. cerevisiae haplotypes
CTL=$B/ci-tmp/introgression-ctl                            # introgression control panel (21 haplotypes)
MAINB=$B/ci-tmp/refine-syng/main/target/release/impg     # impg main $MAIN, built by experiments/refine-syng
GAP=30000                                                  # --syng-max-chain-gap of every SYNG query of the paper
THREADS=${THREADS:-16}
CORES=${CORES:-130-145}                                    # set from the idle cores at run time
export TZ=America/Phoenix
log() { echo "[$(date -Is)] $*" >&2; }
mkdir -p $W/logs $W/out $W/tmp
