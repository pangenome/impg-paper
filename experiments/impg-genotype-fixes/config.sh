# Shared settings of experiments/impg-genotype-fixes (sourced by every script; lambda01).
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # ROOT, TOOLS, log, timed, TZ=America/Phoenix
X=$ROOT/ci-tmp/impg-genotype-fixes            # work directory of this experiment
GG=$ROOT/ci-tmp/genotype-genes                # genotype-genes work directory: read only (graphs, GAFs, projections, regions)
CS=$ROOT/ci-tmp/genotype-check/cosigt/cosigt_smk/.snakemake/singularity   # COSIGT containers: read only
PAF=$ROOT/align/yeast12/fastga/none/paf/aln/alignments.paf
TPA=$ROOT/align/yeast12/fastga/none/tpa/aln/alignments.tpa
PFA=$ROOT/input/yeast12-cer.fa                # the 7 S. cerevisiae panel haplotypes
FULLFA=$ROOT/input/yeast12.fa                 # all 12 haplotypes
SUB=$GG/regions/panel.contigs.txt             # contigs of the 7 panel haplotypes
AGC21=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin/agc   # AGC v2.1 [build 20220506.1]
mkdir -p "$X"
