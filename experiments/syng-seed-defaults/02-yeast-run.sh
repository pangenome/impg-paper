#!/usr/bin/env bash
# One setting on the 7,191 sub48 regions (copy of syng-missing-pairs/02-run.sh): impg query -o bed and impg refine --max-extension 0,
# -d 10k, --syng-max-chain-gap 30000.
# Usage: 02-yeast-run.sh LABEL BASE|FIX|NEW|RATIO|RULE|TILED|ADAPT|SECOND|DOWN THREADS [impg options...]   (writes $W/yeast/runs/syng.LABEL/ and syng.LABEL.done)
# YD, FA and IDX in the environment replace the sub48 directory, FASTA and SYNG index (11-yeast12.sh).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
lab=$1; bin=${!2}; t=$3; shift 3
YD=${YD:-$W/yeast} FA=${FA:-$FA48} IDX=${IDX:-$S/syng/sub48.syng}
IN="-a $IDX --sequence-files $FA --syng-max-chain-gap 30000 $*"
O=$YD/runs/syng.$lab; rm -f $O.done; mkdir -p $O
log "start $lab: $bin ($(git -C $(dirname $bin)/../.. rev-parse --short HEAD)), $IN -d 10k, threads $t, regions $(wc -l < $S/regions/regions.bed)"
tm() { local n=$1; shift; /usr/bin/time -f '%e\t%U\t%M' -o $O/$n.time taskset -c $CORES "$@"; }
tm query $bin query $IN -b $S/regions/regions.bed -d 10k -o bed -t $t -v 1 > $O/q.bed 2> $O/q.err
tm refine0 $bin refine $IN -b $S/regions/regions.bed -d 10k --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t $t -v 1 > $O/r0.tsv 2> $O/r0.err
awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/r0.tsv
log "end $lab: query $(cat $O/query.time), refine0 $(cat $O/refine0.time), q.bed $(wc -l < $O/q.bed) rows, r0 support $(wc -l < $O/r0.sup)"
echo 0 > $O.done
