#!/usr/bin/env bash
# One SYNG setting on the 7,191 sub48 regions of syng-vs-paf-settings: impg query -o bed (projected intervals) and impg refine
# --max-extension 0 (spanning haplotypes on the region as given), as its 04-run.sh with refine on skipped.
# Usage: 03-sub48.sh LABEL BINARY THREADS [impg options...]   (writes $W/s48/runs/syng.g50000.LABEL.d10k/ and its done file;
# the name keeps the syng.g<gap>.<...>.d<d> form that syng-vs-paf-settings 05-eval.py parses)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
lab=$1; bin=$2; t=$3; shift 3
set=syng.g50000.$lab.d10k
O=$W/s48/runs/$set; rm -f $O.done; mkdir -p $O
IN="-a $S/syng/sub48.syng --sequence-files $FA48 --syng-max-chain-gap 50000 $*"
log "start $set: $bin $IN -d 10k, threads $t, regions $(wc -l < $S/regions/regions.bed)"
tm() { local n=$1; shift; /usr/bin/time -f '%e\t%U\t%M' -o $O/$n.time taskset -c $CORES "$@"; }
tm query $bin query $IN -b $S/regions/regions.bed -d 10k -o bed -t $t -v 1 > $O/q.bed 2> $O/q.err
tm refine0 $bin refine $IN -b $S/regions/regions.bed -d 10k --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t $t -v 1 > $O/r0.tsv 2> $O/r0.err
awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/r0.tsv   # refine off keeps every region as given
log "$set wall_s/user_s/maxrss_kib: query $(tail -1 $O/query.time), refine0 $(tail -1 $O/refine0.time)"
log "end $set: q.bed $(wc -l < $O/q.bed) rows, r0 support $(wc -l < $O/r0.sup)"
echo 0 > $O.done
