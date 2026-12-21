#!/usr/bin/env bash
# Debug build of impg 9d150ec (syng_transitive.rs of fix/syng-missing-pairs with only the DEBUGENDS print added) on the tuning
# regions where SYNG has a short interval, then 05-ends.py. Usage: 06-ends.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
DBG=$Y/impg-syng-debug/target/release/impg
mkdir -p $W/ends
log "start ends: $DBG"
python3 -I - $W $S > $W/ends/short.bed <<'PY'
import sys
from collections import defaultdict
sys.path.insert(0, sys.argv[2] + "/scripts")
from svp import union, covered
W, S = sys.argv[1:3]
reg = {f[3]: f for f in (l.rstrip("\n").split("\t") for l in open(f"{W}/regions/regions.bed"))}
half = {l.split("\t")[0]: l.split("\t")[3] for l in open(f"{W}/regions/regions.tsv")}
iv = defaultdict(list)
for l in open(f"{S}/runs/syng.g30000.d10k/q.bed"):
    c, a, b, n = l.split("\t")[:4]
    iv[(n, c)].append((int(a), int(b)))
keep = set()
for l in open(f"{W}/regions/truth.tsv"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "name" and f[2] == "1" and half[f[0]] == "tuning":
        s, e = int(f[4]), int(f[5])
        hit = [x for x in union(iv.get((f[0], f[3]), [])) if x[0] < e and s < x[1]]
        if len(hit) == 1 and (e - s) - covered(hit, s, e) > 50:
            keep.add(f[0])
for n in sorted(keep, key=lambda n: (reg[n][0], int(reg[n][1]))):
    print("\t".join(reg[n]))
PY
log "regions with a short pair: $(wc -l < $W/ends/short.bed)"
SYNG_DEBUG_ENDS=1 taskset -c $CORES $DBG query -a $SYNG --sequence-files $FA --syng-max-chain-gap 30000 -b $W/ends/short.bed -d 10k -o bed -t 8 -v 0 \
  > $W/ends/q.bed 2> $W/ends/debug.err
log "DEBUGENDS lines: $(grep -c DEBUGENDS $W/ends/debug.err)"
python3 -I $W/scripts/05-ends.py $W $S $SPECIES $S/runs/syng.g30000.d10k $W/ends/debug.err $W/ends/ends
log "end ends"
