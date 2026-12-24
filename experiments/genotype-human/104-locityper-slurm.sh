#!/usr/bin/env bash
# Locityper on COSIGT's two published designs, cmrg-hprc (326 CMRG regions, 38 people) and sv-hgsvc (265 SV regions, 64 people), so that our own runs of
# COSIGT, Locityper and impg cover all four tests (user 2026-12-24). The crossed tests run on lambda01 (102-locityper-cross.sh), with the same steps.
#   prep           lambda01: containers as sandboxes (singularity 2.6), k-mer counts and the pilot databases of cmrg-hprc to K
#   db PART        one of 16 parts of the sv-hgsvc databases, both versions (target, and augment for 1.8.2)
#   reads N        reads of sample-test N of the list (03-reads.sh as in 100-locityper.sh), BAM to K/TEST/reads
#   genotype N V   preproc and genotype of sample-test N with version V, calls and logs to K/TEST/gt.V
#   submit         octopus01: Slurm arrays of reads and db, prints their job ids R and D
#   submit-gt R D  octopus01: Slurm arrays of genotype, after R and D, 1.8.2 before 1.2.0
#   submit-new     octopus01: genotype of the leave-all-out tests, with TS="cmrg-new sv-new" (105-new-people.sh locdb first), data in KD
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); mode=$1; X=/moosefs/guarracino/impg-paper/genotype-human-cross; K=${K:-/moosefs/guarracino/impg-paper/genotype-human-locityper}
SVH=/moosefs/guarracino/impg-paper/genotype-human-sv; TS=${TS:-cmrg-hprc sv-hgsvc}; KD=${KD:-$K}; V8=1.8.2--hd612981_0; V2=1.2.0--ha6fb395_0; LC=/scratch/guarracino/tmp/impg-paper/cross; NP=16
XS=$X/scripts; [ $KD = $K ] || XS=$S0; bed_of() { (S0=$XS; TEST=$1; source "$S0/tests.sh"; echo "$BED"); }
list() { for t in $TS; do (S0=$XS; TEST=$t; source "$S0/tests.sh"; for s in $SAMPLES; do echo "$t $s"; done); done; }
conf() {
  mkdir -p "$LC/ref" "$LC/tmp" "$LC/loc"; exec 9> "$LC/conf.lock"; flock 9
  rsync -a "$X/ref/" "$K/GRCh38.primary.k25.jf" "$LC/ref/"
  [ -d "$LC/bwa-sandbox" ] || { rsync -a "$X/bwa-sandbox/" "$LC/bwa-sandbox.$$/"; mv "$LC/bwa-sandbox.$$" "$LC/bwa-sandbox"; }
  exec 9>&-; ROOT=$LC; export GNU_TIME=/gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time
  source "$X/scripts/yeast235-config.sh"; export PATH=$PATH:$TOOLS TMPDIR=$LC/tmp
  REF=$LC/ref/GRCh38.primary_assembly.genome.fa; DECOY=$LC/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa; JF=$LC/ref/GRCh38.primary.k25.jf; RES=$X/scripts/resources; READS=$LC/reads
  B="-B /scratch -B /moosefs"; [ "$(readlink -f /scratch)" = /scratch ] || B="$B -B $(readlink -f /scratch)"; BWA="singularity -s exec $B $LC/bwa-sandbox bwa"
  declare -p ROOT REF DECOY RES READS BWA > "$LC/loc/conf.$$"; echo "source $X/scripts/yeast235-config.sh; export PATH=\$PATH:\$TOOLS TMPDIR=$LC/tmp" >> "$LC/loc/conf.$$"
}
failed() { sed 's/\x1b\[[0-9;]*m//g' "$1" | grep -c "ERROR\] Error in locus" || [ $? = 1 ]; }   # regions that Locityper reports as failed, scored as no call
case $mode in
prep)
  L=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/locityper; mkdir -p "$K"/{containers,logs,cmrg-hprc/reads,sv-hgsvc/reads}
  for v in $V8 $V2; do [ -d "$K/containers/$v" ] || apptainer build --sandbox "$K/containers/$v" "$L/containers/locityper-$v.sif"; done
  for d in "$K/containers/$V8" "$K/containers/$V2" "$X/bwa-sandbox"; do mkdir -p "$d/scratch" "$d/moosefs" "$d/mnt/sdb1/scratch"; done   # mount points
  rsync -a "$L/GRCh38.primary.k25.jf" "$K/"; rsync -a "$L/cmrg-hprc/db.$V8.aug/" "$K/cmrg-hprc/db.$V8/"; rsync -a "$L/cmrg-hprc/db.$V2/" "$K/cmrg-hprc/db.$V2/"
  for v in $V8 $V2; do [ "$(ls "$K/cmrg-hprc/db.$v"/loci/*/success | wc -l)" -eq 326 ]; done
  ln -sfn "$SVH/reads/NA24385" "$K/sv-hgsvc/reads/NA24385"; du -sh "$K";;
db)
  p=$2; conf; T=$SLURM_CPUS_PER_TASK; R=$SVH/cosigt-run/results/bedtools/getfasta
  for v in $V8 $V2; do D=$K/sv-hgsvc/db.$v/p$p; [ ! -s "$D.done" ] || continue; mkdir -p "$D"
    awk -F'\t' -v OFS='\t' -v r="$R" -v n=$NP -v p="$p" 'NR % n == p {k = $1 "_" $2 "_" $3; print $1, $2, $3, k, r "/" $1 "/" k "/" k ".fasta.gz"}' "$(bed_of sv-hgsvc)" > "$D.bed"; n=$(wc -l < "$D.bed")
    timed "$K/logs/steps.db.$p.tsv" "target.$v.$p" singularity -s exec $B "$K/containers/$v" locityper target -d "$D" -r "$REF" -j "$JF" -L "$D.bed" -@ "$T" > "$D.target.log" 2>&1
    [ "$(ls "$D"/loci/*/success | wc -l)" -eq "$n" ]
    if [ $v = $V8 ]; then timed "$K/logs/steps.db.$p.tsv" "augment.$v.$p" singularity -s exec $B "$K/containers/$v" locityper augment -d "$D" -@ "$T" > "$D.augment.log" 2>&1; [ "$(ls "$D"/loci/*/haplotypes-basis.fa.gz | wc -l)" -eq "$n" ]; fi
    echo 0 > "$D.done"; done;;
reads)
  read -r t s <<< "$(list | sed -n "$2p")"; O=$K/$t/reads/$s; [ ! -s "$O/realigned.bam.bai" ] || { echo "$t $s: BAM there, kept"; exit 0; }
  conf; C=$SVH/cram; [ -s "$C/$s.final.cram.ok" ] || C=$X/cram; W1=$LC/loc/reads.$t; mkdir -p "$W1"; echo done > "$W1/bwa_index.done"
  { cut -f1-3 "$(bed_of "$t")"; echo -e 'chr17\t72062000\t76562000'; awk -v OFS='\t' '$2 < 1e7 {print $1, 0, $2}' "$REF.fai"; } > "$W1/$s.bed"
  CONF=$LC/loc/conf.$$ READS_OUT=$W1 READS_CRAM=$C READS_BED=$W1/$s.bed bash "$S0/03-reads.sh" "$s" "$SLURM_CPUS_PER_TASK"
  samtools quickcheck "$W1/$s/realigned.bam"; mkdir -p "$O"; rsync -a --exclude '*.fq.gz' --exclude realigned.bam.bai "$W1/$s/" "$O/"; cmp "$W1/$s/realigned.bam" "$O/realigned.bam"
  cp "$W1/$s/realigned.bam.bai" "$O/bai.part"; mv "$O/bai.part" "$O/realigned.bam.bai"; rm -r "$W1/$s" "$W1/$s.bed" "$LC/loc/conf.$$";;
genotype)
  read -r t s <<< "$(list | sed -n "$2p")"; v=$3; conf; T=$SLURM_CPUS_PER_TASK; G=$KD/$t/gt.$v; n=$(wc -l < "$(bed_of "$t")"); a=$KD/$t/reads/$s/realigned.bam
  [ ! -s "$G/$s.done" ] || { echo "$t $s $v: done, kept"; exit 0; }
  D=$KD/$t/db.$v; [ -d "$D/loci" ] || D=$(ls -d "$D"/p*/); w=$LC/loc/$t.$s.$v; mkdir -p "$w" "$G"; I="singularity -s exec $B $K/containers/$v locityper"
  timed "$K/logs/steps.$t.$v.$s.tsv" "$s.preproc.$v" $I preproc -a "$a" -r "$REF" -j "$JF" -o "$w/pre" -@ "$T" > "$G/$s.preproc.log" 2>&1
  timed "$K/logs/steps.$t.$v.$s.tsv" "$s.genotype.$v" $I genotype -a "$a" -r "$REF" -p "$w/pre" -d $D -o "$w/gt" -s 1 -@ "$T" > "$G/$s.log" 2>&1
  k=$(ls "$w"/gt/loci/*/res.json.gz | wc -l); [ $((k + $(failed "$G/$s.log"))) -eq "$n" ]
  rsync -a --prune-empty-dirs --include '*/' --include res.json.gz --exclude '*' "$w/gt/loci" "$G/$s/"; [ "$(ls "$G/$s"/loci/*/res.json.gz | wc -l)" -eq "$k" ]
  echo 0 > "$G/$s.done"; rm -r "$w" "$LC/loc/conf.$$";;
submit|submit-gt|submit-new)
  sb() { sbatch --parsable -p workers,tux -x octopus05 -t 3-00:00:00 -o "$K/logs/%x.%a.log" "$@"; }; J="bash $S0/104-locityper-slurm.sh"
  if [ $mode = submit-new ]; then n=$(list | wc -l)   # after the runs of the four tests, 1.8.2 before 1.2.0
    for v in $V8 $V2; do ni=2000; [ $v = $V8 ] || ni=3000; TS="$TS" KD="$KD" sb -J "loc-new-${v%%-*}" -a "${A:-1-$n}%16" -c 8 --mem 48G --nice=$ni --export=ALL --wrap "$J genotype \$SLURM_ARRAY_TASK_ID $v"; done; exit 0; fi
  [ "$(list | wc -l)" -eq 102 ]
  if [ $mode = submit ]; then
    echo "R $(sb -J loc-reads -a 1-102%8 -c 12 --mem 48G --wrap "$J reads \$SLURM_ARRAY_TASK_ID") D $(sb -J loc-db -a 0-$((NP - 1))%8 -c 8 --mem 48G --wrap "$J db \$SLURM_ARRAY_TASK_ID")"; exit 0; fi
  for v in $V8 $V2; do ni=0; [ $v = $V8 ] || ni=1000
    sb -J "loc-cmrg-${v%%-*}" -a 1-38%8 -c 8 --mem 32G --nice=$ni -d "aftercorr:$2" --wrap "$J genotype \$SLURM_ARRAY_TASK_ID $v"
    sb -J "loc-sv-${v%%-*}" -a 39-102%16 -c 8 --mem 48G --nice=$ni -d "aftercorr:$2,afterok:$3" --wrap "$J genotype \$SLURM_ARRAY_TASK_ID $v"; done;;
*) echo "unknown mode $mode" >&2; exit 1;;
esac
