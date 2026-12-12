# Shared settings of experiments/genotype-genes (sourced by every script; lambda01).
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # ROOT, TOOLS, log, timed, TZ=America/Phoenix
W=$ROOT/ci-tmp/genotype-genes                 # work directory of this experiment
S=$W/scripts                                  # copy of experiments/genotype-genes
G=$ROOT/ci-tmp/genotype-check                 # genotype-cosigt work directory: read only (COSIGT clone, containers, inputs, scorers)
K=$ROOT/ci-tmp/syncmer-k/k63                  # k=63 SYNG index, packs and GAFs of the 9 samples (experiments/syncmer-k): read only
Y=$ROOT/analysis/yeast12/genotype             # eval alignment and truth of genotype_score.py: read only
IMPG_NEW=${IMPG_NEW:-$ROOT/ci-tmp/syncmer-k/impg-0e25462/target/release/impg}   # default impg main 0e25462; set IMPG_NEW to use another build (genotype defaults span 0.3, anchor ratio 0.02)
PFA=$ROOT/input/yeast12-cer.fa                # the 7 panel haplotypes
SGD_GFF=$ROOT/ref/sgd/saccharomyces_cerevisiae.gff.gz
FASTGA_PAF=$ROOT/align/yeast12/fastga/none/paf/aln/alignments.paf
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
truth_of() { case $1 in sra.AIS|pos.AIS.*) echo "AIS#1,AIS#2";; pos.S288C.*) echo "S288C#0,S288C#0";; sim.*) echo "BBF#1,BBF#2";; *) log "no truth for $1"; return 1;; esac; }
mkdir -p "$W"
