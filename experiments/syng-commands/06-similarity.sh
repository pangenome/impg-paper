#!/usr/bin/env bash
# impg similarity --gfa-engine poa -d 100 on the 20 regions of experiments/refine-syng (out/regions.bed), on the SYNG index of
# yeast12-cer and on the FastGA PAF of yeast12, both restricted to the 7 S. cerevisiae haplotypes, then 06-similarity-compare.py.
# Usage: 06-similarity.sh <build name> [BED] (binary copied to $W/bin/<name>.impg; output in similarity/<name>[-<BED name>])
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BED=${2:-$B/ci-tmp/refine-syng/out/regions.bed}
U=$W/bin/$1.impg; O=$W/similarity/$1${2:+-$(basename $2 .bed)}; mkdir -p $O
log "start: $U, $(wc -l < $BED) regions of $BED, $THREADS threads on cores $CORES"
run() { # name, then the input options
  local n=$1; shift
  taskset -c $CORES /usr/bin/time -v -o $O/$n.time $U similarity "$@" --sequence-files $SFA --subset-sequence-list $CER -b $BED \
    --gfa-engine poa -d 100 -t $THREADS -v 1 > $O/$n.tsv 2> $O/$n.log
  log "$n: $(($(wc -l < $O/$n.tsv) - 1)) pairs, $(grep -E 'Elapsed|Maximum res' $O/$n.time | awk '{print $NF}' | tr '\n' ' ')"
}
run syng -a $SYNG --syng-max-chain-gap $GAP
run paf -a $PAF -i $PAF.impg
/usr/bin/python3 -I $W/scripts/06-similarity-compare.py $BED $O/syng.tsv $O/paf.tsv > $O/compare.tsv 2> $O/compare.log
cat $O/compare.tsv >&2
log end
