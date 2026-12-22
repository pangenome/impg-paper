#!/usr/bin/env bash
# Transitive SYNG queries (impg query -x -m 2) on 400 random yeast regions, all settings at the same time, 16 threads each:
# old defaults, 4 alone, the PR (4 then 3 then 2 in every hop), and 4 then 3 then 2 with the searches with 3 and 2 only in the first hop (impg branch exp/syng-first-hop).
# "On another chromosome": output whose chromosome name differs from that of the region. Usage: 30-transitive.sh   (writes $W/logs/transitive.txt)
set -euo pipefail
source "$(dirname "$0")/config.sh"
cd $W; D=dbg/trans; mkdir -p $D; shuf -n 400 --random-source=<(yes 42) $S/regions/regions.bed > $D/r.bed
run() { local n=$1 b=$2; shift 2; /usr/bin/time -f "$n %e s wall %U s user %M KiB" taskset -c $CORES $b query -a $S/syng/sub48.syng --sequence-files $FA48 --syng-max-chain-gap 30000 \
  -b $D/r.bed -d 10k -x -m 2 -o bed -t 16 -v 0 "$@" > $D/$n.bed 2> $D/$n.err; }
pids=""; run old $SECOND --syng-seed-walk-anchors 5 --syng-seed-rescue-anchors 0 --syng-min-chain-ratio 0 & pids+=" $!"; run only4 $SECOND --syng-seed-rescue-anchors 0 & pids+=" $!"
run new $SECOND & pids+=" $!"; run firsthop $DOWN & pids+=" $!"; for p in $pids; do wait $p; done
{ tail -qn 1 $D/{old,only4,new,firsthop}.err
  for n in old only4 new firsthop; do awk -F'\t' -v n=$n 'NR == FNR {split($1, a, "#"); c[$4] = a[3]; next} {split($1, a, "#"); s = a[3]; sub(/_.*/, "", s); b = $3 - $2; t += b; if (s != c[$4]) o += b; h[$4, a[1], a[2]] = 1}
    END {for (x in h) m++; printf "%s: rows %d, region-haplotype pairs %d, output %.2f Mb, on another chromosome %.2f Mb\n", n, FNR, m, t / 1e6, o / 1e6}' $D/r.bed $D/$n.bed; done; } > logs/transitive.txt
