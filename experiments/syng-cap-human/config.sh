# Shared settings of syng-cap-human (SYNG seed cap c x 2 x N haplotypes on human CMRG regions and multi-copy genes). Runs on lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/syng-cap-human                                    # this experiment's work directory
GH=$Y/ci-tmp/genotype-human                                   # genotype-human (read only): SYNG indexes, COSIGT PAFs, partitions
IDXS=$GH/fair/syng                                            # per-chromosome SYNG index (77 haplotypes of the partition + GRCh38, fair run)
PAF=$GH/cosigt-run/results/minimap2                           # COSIGT minimap2 -x asm20 --eqx -c of each partition to the GRCh38 chromosome
PART=$GH/partitions; GREF=$GH/graph-ref                       # partition FASTA per chromosome, GRCh38 chromosome named grch38#1#CHR
CMRG=$GH/scripts/resources/cmrgs_refined.hprcy1.bed           # 326 COSIGT CMRG regions
BASE=$Y/impg-9d150ec/target/release/impg                      # impg main 9d150ec
FIX=$Y/impg-syng-missing/target/release/impg                  # impg fix/syng-missing-pairs 3bb2a37 (one walk seed per syncmer)
NHAP=78                                                       # haplotypes in every chromosome index (panel.syng.names, sample#hap)
CORES=64-127
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/logs $W/runs $W/regions
