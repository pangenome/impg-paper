# Shared settings of experiments/genotype-human (sourced by every script; lambda01).
# COSIGT human benchmark (Bolognini et al., Genome Biology 2026, doi 10.1186/s13059-026-04242-4) repeated with impg.
# Published inputs: davidebolo1993/cosigt_paper 3d84bf8 (copied to resources/). COSIGT pipeline: davidebolo1993/cosigt master 4b345e6.
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # ROOT, log, timed, TZ=America/Phoenix
W=$ROOT/ci-tmp/genotype-human                 # work directory of this experiment
S=$W/scripts                                  # copy of experiments/genotype-human
RES=$S/resources                              # published COSIGT resources (cosigt_paper 3d84bf8)
G=$ROOT/ci-tmp/genotype-check                 # read only: Snakemake env (mamba) and COSIGT containers pulled for the yeast runs
DL=$W/download                                # downloaded files, one subdirectory per source
REF=$DL/ref/GRCh38.primary_assembly.genome.fa # GENCODE 46 GRCh38 primary assembly: COSIGT reference and read realignment target
DECOY=$DL/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa   # reference of the 1000 Genomes CRAMs (decoding only)
CHM13=$DL/ref/chm13v2.0_maskedY_rCRS.fa.gz
ASM=$DL/asm                                   # HPRC r2 v1.0.1 freeze_2 assemblies of the 38 HPRCy1 samples
PART=$W/partitions                            # per-chromosome assembly FASTA (published id lists + CHM13), COSIGT assemblies.tsv
CRAM=$DL/cram                                 # 1000 Genomes high-coverage CRAMs
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"   # stage 1: the first 5 samples of resources/1000G.hprcy1.txt, fixed before any run
WHOLE=HG00438whole                            # HG00438 realigned from the whole CRAM (03c-whole.sh), the check of the subset realignment
SAMPLES=${SAMPLES:-$PILOT}                    # samples handled by 05, 05b, 06, 08; SAMPLES=$WHOLE SFX=.whole for the whole-CRAM check
SFX=${SFX:-}                                  # suffix of the graph output directory and of the done files of that check
IMPG_COMMIT=8590983                           # impg main 2026-12-12 11:51 -0600 (#418, #420-#422, #424-#426; was aebe6c2 for the SYNG indexes, whose code and syng dependency did not change)
IMPG_DIR=$W/impg-$IMPG_COMMIT
READS=$W/reads; GRAPH=$W/graph$SFX; SYNGD=$W/syng; IDX=$W/impg-index   # per-sample reads, region graphs, SYNG calls, impg indexes of COSIGT's PAFs
# Full run (FULL=1, user 2026-12-16): the 38 HPRCy1 samples at 1X, 2X, 5X and 30X, impg main 4c9ab4f1 (POA scores 2,4,6,2,24,1 #440,
# povu b9ac5d6 #434, --node-mask repeat #437, seqwish #438, gfasort #439). nvme3n1 is 94% full, so every new file goes to /moosefs;
# the inputs shared with the pilot (assemblies, partitions, COSIGT graph-phase outputs, SYNG indexes, containers) are read from W.
ALL=$(sed 's|.*/||; s|\.final\.cram$||' "$RES/1000G.hprcy1.txt")   # the 38 samples, in the published order
DEPTHS="1X 2X 5X 30X"                         # COSIGT paper: samtools view -s 42.0333, 42.0667, 42.1667 of the realigned BAM; 30X = the BAM itself
frac_of() { case $1 in 1X) echo 42.0333;; 2X) echo 42.0667;; 5X) echo 42.1667;; *) log "no fraction for $1"; return 1;; esac; }
if [ -n "${FULL:-}" ]; then
  F=/moosefs/guarracino/impg-paper/genotype-human-full
  S=$F/scripts; RES=$S/resources
  IMPG_COMMIT=4c9ab4f1; IMPG_DIR=$F/impg-$IMPG_COMMIT
  CRAM=$F/cram; READS=$F/reads; GRAPH=$F/graph; SYNGD=$F/syng; IDX=$F/impg-index
  SD=""; for s in $ALL; do for d in $DEPTHS; do SD="$SD $s$([ $d = 30X ] || echo _$d)"; done; done
  SAMPLES=${FULL_SAMPLES:-$SD}               # sample-depth names: SAMPLE (30X, as in the pilot) and SAMPLE_1X, SAMPLE_2X, SAMPLE_5X
fi
IMPG_BIN=$IMPG_DIR/target/release/impg
# full run: the binary stays in its local target directory, because impg finds the FastGA binaries built by fastga-rs there
[ -z "${FULL:-}" ] || IMPG_BIN=$W/impg-target-$IMPG_COMMIT/release/impg
SMK=$G/mamba/envs/cosigt/bin/snakemake; PY=$G/mamba/envs/cosigt/bin/python
CS=$G/cosigt/cosigt_smk/.snakemake/singularity   # COSIGT 4b345e6 containers (pulled by genotype-check)
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt
mkdir -p "$W"
