# Settings for the positive-control, end-call and rDNA checks (scripts 07-13), sourced by every one of them. Runs on lambda01 only.
[ "$(hostname -s)" = lambda01 ] || { echo "07-ctl-config.sh: run on lambda01, not $(hostname -s)" >&2; exit 1; }
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$ROOT/ci-tmp/introgression-ctl
S=$W/scripts                                     # copy of experiments/introgression (and yeast235/introgression_call.py)
IMPG=$ROOT/impg-d98a430/target/release/impg     # impg d98a430, not changed here
FA_ALL=$ROOT/input/scrap135-outgroups.fa         # 176 haplotypes, PanSN
SP_ALL=$ROOT/input/scrap135-outgroups.species.tsv
GFF=$ROOT/ref/sgd/saccharomyces_cerevisiae.gff.gz
Y12=$ROOT/analysis/yeast12/fig5                  # yeast12 untangle BEDPE and calls (07-fig5.sh)
Y12FA=$ROOT/input/yeast12.fa
TOOLS=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin   # minimap2, samtools, bedtools
export PATH=$TOOLS:$PATH
T=32
PY=/usr/bin/python3                                # system python with numpy (17-opt-grid.py); the guix profile python has no numpy
ALPECHIN="AHL#0 AIE#0 AVB#0 CPG_1a#0"            # ScRAP strains of the Alpechin clade (Tellini 2024 Supp. Table 2)
export TZ=MST7                                   # MST (-0700), the laptop time zone; POSIX form because the guix date has no tzdata
export TMPDIR=$W/tmp
mkdir -p $W $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
# sgd_fasta: write $W/sgd/R64.fa from the ##FASTA part of the SGD GFF and check its lengths against the GFF chromosome records
sgd_fasta() {
  mkdir -p $W/sgd
  [ -s $W/sgd/R64.fa.fai ] || { zcat $GFF | sed -n '/^##FASTA/,$p' | tail -n +2 > $W/sgd/R64.fa; samtools faidx $W/sgd/R64.fa; }
  zcat $GFF | awk -F'\t' '$3=="chromosome"{print $1"\t"$5}' | sort > $W/sgd/gff.chrlen.tsv
  cut -f1,2 $W/sgd/R64.fa.fai | sort | join -t $'\t' - $W/sgd/gff.chrlen.tsv | awk -F'\t' '{n++; if ($2!=$3) bad++} END{print "R64.fa vs GFF chromosome lengths: " n " compared, " bad+0 " differ"; exit (n<16 || bad>0)}' >&2
}
