#!/usr/bin/env bash
# Reproduce the smoothing pass-2 stall of impg graph on the 176-haplotype S. cerevisiae chrV (lambda01), same options as
# the stalled run (no PAF given, --deterministic), in our own directory; with N > 0, only the first N haplotypes (by fai order).
# Usage: stall-run.sh <impg binary> <N haplotypes or 0 for all> <threads> <cores for taskset> [tag]   (on lambda01)
set -euxo pipefail
BIN=$1; N=$2; T=$3; CORES=$4; TAG=${5:-$(basename $(dirname $(dirname $(dirname $BIN))))}
IN=/scratch/guarracino/tmp/impg-paper/indels/y176/chrV/chrV.fa.gz
W=/scratch/guarracino/tmp/impg-paper/smooth-stall/run-h$N-$TAG
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -rf $W; mkdir -p $W; cd $W
if [ "$N" -gt 0 ]; then
  # haplotype = SAMPLE#HAP prefix of the PanSN name
  cut -f1 $IN.fai | awk -F'#' -v n=$N '{h=$1"#"$2} !(h in s) {s[h]=1; k++} k<=n {print}' > names.txt
  samtools faidx $IN -r names.txt | bgzip -@ 8 > in.fa.gz; samtools faidx in.fa.gz
else ln -s $IN in.fa.gz; ln -s $IN.fai in.fa.gz.fai; ln -s $IN.gzi in.fa.gz.gzi; fi
log "start: $BIN, $N haplotypes ($(wc -l < in.fa.gz.fai) contigs, $(awk '{s+=$2} END {print s}' in.fa.gz.fai) bp), -t $T on cores $CORES"
S=$(date +%s)
rc=0; taskset -c $CORES /usr/bin/time -v $BIN graph --sequence-files $W/in.fa.gz -g $W/impg.gfa --temp-dir $W --deterministic -t $T > graph.log 2>&1 || rc=$?
log "end: exit $rc, wall $(( $(date +%s) - S )) s, pass-2 start $(grep -m1 'Pass 2/2' graph.log | cut -c2-20), gfa md5 $( [ $rc -eq 0 ] && md5sum < impg.gfa | cut -c1-8)"
