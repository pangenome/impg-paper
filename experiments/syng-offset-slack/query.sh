#!/usr/bin/env bash
# Query the tiles of $WIN (column 5 == tile) with one impg build, $P queries in parallel, -t 1 each, -d 0, BED output.
# Usage: query.sh NAME IMPG FASTA [impg query options, including -a ...]  -> $W/out/NAME/<tile>.bed, <tile>.err,
#   stats.tsv (timed.py: label, exit, wall, user, sys, max RSS KiB) and $W/out/NAME.done
set -euxo pipefail
source "$(dirname "$0")/config.sh"
N=$1; I=$2; FA=$3; shift 3
O=$W/out/$N; rm -rf $O $W/out/$N.done; mkdir -p $O
nt=$(awk -F'\t' '$5=="tile"' $WIN | wc -l)
log "start $N: $I ($($I --version)), $nt tiles of $WIN, sequences $FA, options: $*"
t0=$(date +%s.%N)
awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' $WIN | $TS xargs -P $P -L 1 bash -c \
  "python3 $S/timed.py $O/stats.tsv tile:\$0 $O/\$0.bed $O/\$0.err $I query -r \"\$1\" -o bed -d 0 --sequence-files $FA -t 1 $*"
t1=$(date +%s.%N)
[ "$(wc -l < $O/stats.tsv)" -eq $nt ] || { log "ERROR $N: $(wc -l < $O/stats.tsv) of $nt queries recorded"; exit 1; }
nbad=$(awk -F'\t' '$2!=0' $O/stats.tsv | wc -l); [ "$nbad" -eq 0 ] || { log "ERROR $N: $nbad queries exited non-zero"; exit 1; }
printf 'name\t%s\nwall_s\t%s\nsum_query_s\t%s\nmax_rss_kb\t%s\nrows\t%s\nimpg\t%s\nwindows\t%s\noptions\t%s\nload1\t%s\nconcurrent\t%s\n' $N "$(echo "$t1 - $t0" | bc)" \
  "$(awk -F'\t' '{s+=$3} END{print s}' $O/stats.tsv)" "$(awk -F'\t' '$6>m{m=$6} END{print m}' $O/stats.tsv)" "$(cat $O/*.bed | wc -l)" "$I" "$WIN" "$*" "$(cut -d' ' -f1 /proc/loadavg)" "${CONCURRENT:-no}" > $W/out/$N.done
log "end $N: $(cat $O/*.bed | wc -l) rows, wall $(echo "$t1 - $t0" | bc) s"
