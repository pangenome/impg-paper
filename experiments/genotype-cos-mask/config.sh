# Shared settings of experiments/genotype-cos-mask (sourced by every script; lambda01).
# Node mask for impg genotype cos (graph path), designed and tuned on the yeast genotype-genes graph path only;
# the human CMRG pilot (experiments/genotype-human) is the holdout, run once with the final design.
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # ROOT, log, TZ=America/Phoenix
W=$ROOT/ci-tmp/genotype-cos-mask              # work directory of this experiment
S=$W/scripts                                  # copy of experiments/genotype-cos-mask
GG=$ROOT/ci-tmp/genotype-genes                # read only: yeast region graphs, GAFs, proj_wq projections, scorers' inputs
G=$ROOT/ci-tmp/genotype-check                 # read only: COSIGT clone and containers, genotype_score.py
Y=$ROOT/analysis/yeast12/genotype             # read only: truth alignment of genotype_score.py
GH=$ROOT/ci-tmp/genotype-human                # read only until the holdout run: human pilot inputs
CS=$G/cosigt/cosigt_smk/.snakemake/singularity
SET=all                                       # the 1,053 all-gene regions of genotype-genes
BED=$GG/regions/$SET.refined.bed
SAMPLES="sim.2 sim.5 sim.10 sim.30 sra.AIS pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
TUNED="sim.2 sim.5 sim.10 sim.30 pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"   # the 8 samples the target averages
HOLDOUT=sra.AIS                               # yeast holdout, never used to choose
truth_of() { case $1 in sra.AIS|pos.AIS.*) echo "AIS#1,AIS#2";; pos.S288C.*) echo "S288C#0,S288C#0";; sim.*) echo "BBF#1,BBF#2";; *) log "no truth for $1"; return 1;; esac; }
mkdir -p "$W"
