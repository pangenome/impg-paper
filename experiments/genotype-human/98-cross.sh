#!/usr/bin/env bash
# The two crossed benchmarks of tests.sh, cmrg-hgsvc and sv-hprc (user 2026-12-22), with the steps of the other two: every region set then covers
# both cohorts, and a difference between CMRG and SV results no longer mixes regions and people. Everything under X (/moosefs).
# Reads: 97 of the 102 sample-tests need a subset realignment (03-reads.sh keeps the pairs within 20 kb of its regions). HG00733 and HG02818 are
# in both cohorts, so their reads for both region sets exist, and NA24385 is realigned whole (94-sv-reads.sh).
#   prep               lambda01: reference, bwa index, bwa container (sandbox for singularity 2.6), sequence indexes, 4 CRAMs, links to the 5 BAMs
#   check TEST SAMPLE  tux node: 03-reads.sh there against a BAM made on lambda01 (md5 of the records)
#   submit CPUS MEM    octopus01: the 97 sample-tests as one Slurm array on the tux partition (the nodes also run other jobs of the queue)
#   job N              one task of the array: sample-test N of the list, FASTQ and temporary files on /scratch, BAM to X/TEST/reads/SAMPLE
# Then per TEST: 93-sv-prep.sh cosigt and recruit on lambda01, 95-sv-run.sh submit on octopus01.
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd); mode=$1; source "$S0/tests.sh"
LC=$TP/cross; A=https://1000genomes.s3.amazonaws.com
# 97 lines "TEST SAMPLE", the small region set first
list() { for t in cmrg-hgsvc sv-hprc; do (TEST=$t; source "$S0/tests.sh"; for s in $SAMPLES; do case $s in HG00733|HG02818|NA24385) ;; *) echo "$t $s";; esac; done); done; }
tux_conf() {
  mkdir -p "$LC/ref" "$LC/tmp"; rsync -a "$X/ref/" "$LC/ref/"
  cat > "$LC/conf.$$" <<C
ROOT=$LC; export GNU_TIME=$([ -x /usr/bin/time ] && echo /usr/bin/time || echo /gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time)
source $S0/yeast235-config.sh; export PATH=\$PATH:\$TOOLS TMPDIR=$LC/tmp
RES=$S0/resources; REF=$LC/ref/GRCh38.primary_assembly.genome.fa; DECOY=$LC/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa; READS=$LC/reads
BWA="singularity -s exec -B /scratch $LC/bwa-sandbox bwa"
C
  mv "$LC/conf.$$" "$LC/conf.sh"   # other tasks of this node read it
  [ -d "$LC/bwa-sandbox" ] || { rsync -a "$X/bwa-sandbox/" "$LC/bwa-sandbox.$$/"; mv "$LC/bwa-sandbox.$$" "$LC/bwa-sandbox"; }
  source "$LC/conf.sh"; samtools --version | head -1 >&2; { $BWA 2>&1 || [ $? = 1 ]; } | grep Version >&2
}
# realign TEST SAMPLE CRAMDIR OUT: 03-reads.sh on this node
realign() { (TEST=$1; source "$S0/tests.sh"; mkdir -p "$4"; echo done > "$4/bwa_index.done"
  CONF=$LC/conf.sh READS_OUT=$4 READS_CRAM=$3 READS_BED=$BED bash "$S0/03-reads.sh" "$2" "${T:-16}"); }
# cram SAMPLE: CRAM + CRAI of a HPRCy1 sample from the 1000 Genomes AWS mirror, md5 against the sequence indexes (as 58-holdout-aws-cram.sh)
cram() { local s=$1 k p key="" x md5 got; cd "$X/cram"; [ ! -s "$s.final.cram.ok" ] || return 0
  k=$(grep -o "ERR[0-9]*/$s.final.cram" "$S0/resources/1000G.hprcy1.txt")
  for p in 1000G_2504_high_coverage/data 1000G_2504_high_coverage/additional_698_related/data; do curl -sfI "$A/$p/$k" > /dev/null && { key=$p/$k; break; }; done
  [ -n "$key" ] || { log "$s: $k not on $A"; exit 1; }
  md5=$(awk -F'\t' -v f="$s.final.cram" '$1 ~ "/"f"$" {print $2}' 1000G_*.sequence.index | sort -u); [ "$(echo "$md5" | grep -c .)" -eq 1 ] || { log "$s: md5 in the sequence indexes: '$md5'"; exit 1; }
  for x in "" .crai; do timed "$X/logs/download.tsv" "$s.final.cram$x.aws" curl -sS --retry 20 --retry-all-errors -o "$s.final.cram$x.part" "$A/$key$x"; mv "$s.final.cram$x.part" "$s.final.cram$x"; done
  got=$(md5sum < "$s.final.cram" | cut -d' ' -f1); [ "$got" = "$md5" ] || { log "$s: md5 $got differs from the index md5 $md5"; exit 1; }
  samtools quickcheck "$s.final.cram"; echo "$md5" > "$s.final.cram.ok"; log "$s: $(stat -c %s "$s.final.cram") bytes, md5 $md5 ok"; }
case $mode in
prep)
  source "$S0/config.sh"; mkdir -p "$X"/{ref,cram,logs,cmrg-hgsvc/reads,sv-hprc/reads}
  rsync -a --exclude '*.gz' "$DL/ref/" "$X/ref/"; cp "$DL"/cram/1000G_*.sequence.index "$X/cram/"
  [ -d "$X/bwa-sandbox" ] || /usr/bin/apptainer build --sandbox "$X/bwa-sandbox" "$W/containers/2f5380967440a83c1bd58df97f9c8625.simg"
  mkdir -p "$X/bwa-sandbox/scratch"   # singularity 2.6 binds /scratch only on an existing directory
  for s in HG00438 HG00621 HG00673 HG00735; do rsync -a "$DL/cram/$s.final.cram" "$DL/cram/$s.final.cram.crai" "$X/cram/"; rsync -a "$DL/cram/$s.final.cram.ok" "$X/cram/"; done
  for s in HG00733 HG02818; do [ -s "$W/reads/$s/realigned.bam.bai" ] && [ -s "$SVH/reads/$s/realigned.bam.bai" ]
    ln -sfn "$W/reads/$s" "$X/cmrg-hgsvc/reads/$s"; ln -sfn "$SVH/reads/$s" "$X/sv-hprc/reads/$s"; done
  ln -sfn "$SVH/reads/NA24385" "$X/cmrg-hgsvc/reads/NA24385"
  n=$(list | wc -l); log "prep: $n sample-tests to realign, $(du -sh "$X" | cut -f1) in $X"; [ "$n" -eq 97 ];;
check)
  t=$2; s=$3; tux_conf; realign "$t" "$s" "$SVH/cram" "$LC/check"
  a=$(samtools view "$LC/check/$s/realigned.bam" | md5sum); b=$(samtools view "$X/check/$t.$s.bam" | md5sum)
  log "check $t $s: here $a, lambda01 $b"; [ "$a" = "$b" ]; echo ok > "$X/check/ok";;
submit)
  [ -s "$X/check/ok" ]; sbatch -p tux -c "$2" --mem "$3" -t 6:00:00 -J cross-reads -a 1-97 -o "$X/logs/reads.%a.log" --wrap "bash $S0/98-cross.sh job \$SLURM_ARRAY_TASK_ID";;
job)
  read -r t s <<< "$(list | sed -n "$2p")"; O=$X/$t/reads/$s; C=$SVH/cram; T=$SLURM_CPUS_PER_TASK
  mkdir -p "$LC"; exec 9> "$LC/conf.lock"; flock 9; tux_conf; exec 9>&-
  log "start $t $s on $(hostname -s), $T threads"; [ ! -s "$O/realigned.bam.bai" ] || { log "$t $s: BAM there, kept"; exit 0; }
  if [ "$t" = sv-hprc ]; then C=$X/cram; cram "$s"; cd /; fi
  realign "$t" "$s" "$C" "$LC/reads/$t"; D=$LC/reads/$t/$s
  rsync -a --exclude '*.fq.gz' --exclude realigned.bam.bai "$D/" "$O/"; cmp "$D/realigned.bam" "$O/realigned.bam"
  cp "$D/realigned.bam.bai" "$O/bai.part"; mv "$O/bai.part" "$O/realigned.bam.bai"; rm -r "$D"; log "ok $t $s";;
*) echo "unknown mode $mode" >&2; exit 1;;
esac
