#!/usr/bin/env bash
# One setting on all regions: impg query -o bed (projected intervals), refine --max-extension 0 (refine off: spanning on the
# region as given) and refine with its default extension (refine on), then the truth on the refined windows.
# Usage: [R1=0] 04-run.sh paf D THREADS | [R1=0] 04-run.sh syng GAP D THREADS   (writes $W/runs/<setting>/ and its done file;
# R1=0 skips refine on, which on SYNG evaluates up to 51 x 51 flank pairs per 100 kb tile)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
tool=$1
if [ $tool = paf ]; then d=$2; t=$3; set=paf.d$d; IN="-a $PAF -i $IDX"
else g=$2; d=$3; t=$4; set=syng.g$g.d$d; IN="-a $SYNG --sequence-files $FA --syng-max-chain-gap $g"; fi
O=$W/runs/$set; rm -f $O.done; mkdir -p $O
log "start $set: $IN -d $d, threads $t, regions $(wc -l < $W/regions/regions.bed)"
tm() { local n=$1; shift; /usr/bin/time -f '%e\t%U\t%M' -o $O/$n.time taskset -c $CORES "$@"; }   # its stderr goes to the step's .err
tm query $IMPG query $IN -b $W/regions/regions.bed -d $d -o bed -t $t -v 1 > $O/q.bed 2> $O/q.err
tm refine0 $IMPG refine $IN -b $W/regions/regions.bed -d $d --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t $t -v 1 > $O/r0.tsv 2> $O/r0.err
awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/r0.tsv   # refine off keeps every region as given
R1=${R1:-1}
if [ $R1 = 1 ]; then
tm refine1 $IMPG refine $IN -b $W/regions/regions.bed -d $d --pansn-mode haplotype --support-output $O/r1.sup -t $t -v 1 > $O/r1.tsv 2> $O/r1.err
{ printf 'name\tchrom\tstart\tend\n'; awk -F'\t' 'NR > 1 {print $4 "\t" $1 "\t" $2 "\t" $3}' $O/r1.tsv; } > $O/r1.windows.tsv
python3 -I $W/scripts/03-truth.py $O/r1.windows.tsv $W/truth $O/r1.truth.tsv 2> $O/r1.truth.log
fi
log "$set wall_s/user_s/maxrss_kib: query $(tail -1 $O/query.time), refine0 $(tail -1 $O/refine0.time), refine1 $([ $R1 = 1 ] && tail -1 $O/refine1.time || echo skipped)"
log "end $set: q.bed $(wc -l < $O/q.bed) rows, r0 support $(wc -l < $O/r0.sup), r1 $([ $R1 = 1 ] && echo "support $(wc -l < $O/r1.sup), extended $(awk -F'\t' 'NR > 1 && ($7 || $8)' $O/r1.tsv | wc -l) regions" || echo skipped)"
echo 0 > $O.done
