#!/usr/bin/env bash
# impg depth over the 17 S288C#0 chromosomes on the SYNG index of yeast12-cer and on the FastGA PAF of yeast12 restricted to the
# same 5 samples (ABA, AIC, AIS, CIH, S288C), then the per-base agreement of depth and of the samples present (05-depth-compare.py).
# Usage: 05-depth.sh <build name> (binary copied to $W/bin/<name>.impg)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/depth/$1; mkdir -p $O
grep '^S288C#0#' $SFA.fai | awk -v OFS='\t' '{print $1, 0, $2}' > $O/s288c.bed
cut -d'#' -f1 $CER | sort -u | paste -sd, > $O/samples.txt
log "start: $U, $(wc -l < $O/s288c.bed) S288C#0 sequences, $(awk '{s+=$3} END{print s}' $O/s288c.bed) bp, samples $(cat $O/samples.txt), $THREADS threads on cores $CORES"
run() { # name, then the input options
  local n=$1; shift
  taskset -c $CORES /usr/bin/time -v -o $O/$n.time $U depth "$@" --sequence-files $SFA -b $O/s288c.bed --samples $(cat $O/samples.txt) \
    -O $O/$n -t $THREADS -v 1 2> $O/$n.log
  log "$n: $(grep -vc '^#' $O/$n.depth.tsv) intervals, $(grep -E 'Elapsed|Maximum res' $O/$n.time | awk '{print $NF}' | tr '\n' ' ')"
}
run syng -a $SYNG --syng-max-chain-gap $GAP
run paf -a $PAF -i $PAF.impg
/usr/bin/python3 -I $W/scripts/05-depth-compare.py $O/s288c.bed $O/syng.depth.tsv $O/paf.depth.tsv > $O/compare.tsv 2> $O/compare.log
cat $O/compare.tsv >&2
log end
