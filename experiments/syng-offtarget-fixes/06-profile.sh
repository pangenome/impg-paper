#!/usr/bin/env bash
# Cost of reading anchors past the query edges: SYNG_PROFILE stage times (emit = syncmer lookup and GBWT locate, chain = SweepGA
# chaining, refine = BiWFA end projection), summed over the 100 yeast11 2 kb windows and 100 5 kb windows, one query at a time, -t 1,
# floor 0 vs 2, 5, 10, 20 kb (de62091). Usage: 06-profile.sh   (writes $W/tables/profile.yeast11.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p $W/prof $W/tables
echo -e "kind\tfloor_bp\tqueries\temit_s\tchain_s\trefine_s\tanchors\twall_s" > $W/tables/profile.yeast11.tsv
for kind in w2000 w5000; do
  for m in 0 2000 5000 10000 20000; do
    awk -F'\t' -v k=$kind '$5==k{print $1}' $Y11W/windows.tsv > $W/prof/$kind.regions
    t0=$(date +%s.%N)
    while read r; do
      SYNG_PROFILE=1 taskset -c $CORES $FLANK query -a $Y11/yeast11.syng -r $r -o bed -d 0 --sequence-files $Y11/yeast11.fa -t 1 --syng-seed-drop-top-fraction 0 --syng-min-scaffold-mass $m 2>&1 > /dev/null | grep '^PROF \(emit\|chain_anchors\|refine\)'
    done < $W/prof/$kind.regions > $W/prof/$kind.$m.prof
    wall=$(echo "$(date +%s.%N) - $t0" | bc)
    python3 - $W/prof/$kind.$m.prof $kind $m $(wc -l < $W/prof/$kind.regions) $wall >> $W/tables/profile.yeast11.tsv <<'PY'
import sys, re
f, kind, m, n, wall = sys.argv[1:]
def sec(x):
    v, u = re.match(r"([\d.]+)(ns|µs|us|ms|s)$", x).groups()
    return float(v) * {"ns": 1e-9, "µs": 1e-6, "us": 1e-6, "ms": 1e-3, "s": 1}[u]
t = {"emit": 0, "chain_anchors": 0, "refine": 0}; anchors = 0
for l in open(f):
    k, v = l.split()[1].split("=")
    t[k] += sec(v)
    if k == "chain_anchors": anchors += int(re.search(r"total_anchors=(\d+)", l).group(1))
print(f"{kind}\t{m}\t{n}\t{t['emit']:.3f}\t{t['chain_anchors']:.3f}\t{t['refine']:.3f}\t{anchors}\t{float(wall):.1f}")
PY
    log "profile $kind floor $m: $(tail -1 $W/tables/profile.yeast11.tsv)"
  done
done
