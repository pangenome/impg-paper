#!/usr/bin/env bash
# Why impg query returns fewer bases with a larger -d on the SYNG index. impg allows in a chain of matches a gap of max(region length + max(-d, 1 kb), 3 kb), at most --syng-max-chain-gap (30 kb here).
# We run -d 0, and -d 25k with the gap that each region has with -d 0 (one call per value of the gap), and count the bases of the smaller distance that the larger one does not return.
# Usage: 11-syng-gap.sh JOBS   (lambda01, after 02-yeast.sh, writes $W/gap/ and $W/tables/syng-gap.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$W/gap; mkdir -p $O/bed $O/out; cd $O; echo running > done; trap 'echo $? > $O/done' EXIT; export IMPG FA SYNG
q() { $IMPG query -a $SYNG --sequence-files $FA --syng-max-chain-gap $1 -b $2 -d $3 -o bed -t $4 -v 1; }; export -f q; N="taskset -c $CORES nice -n 10"
awk -F'\t' -v OFS='\t' 'NR > 1 {g = $8 + 1000; if (g < 3000) g = 3000; if (g > 30000) g = 30000; print $5, $6, $7, $1, g}' $S/regions/regions.tsv | sort -s -k5,5n | awk -F'\t' -v OFS='\t' '$5 != g {if (g) close(f); g = $5; f = "bed/" g} {print $1, $2, $3, $4 > f}'
log "start: $(cat bed/* | wc -l) regions, $(ls bed | wc -l) values of the gap"
$N bash -c "q 30000 $S/regions/regions.bed 0 $1" > d0.bed 2> d0.err; log "-d 0: $(wc -l < d0.bed) rows"
ls bed | $N xargs -P $1 -I{} bash -euo pipefail -c 'q {} bed/{} 25k 1 > out/{}.bed 2> out/{}.err'; cat out/*.bed > d25k.bed; log "-d 25k with the gap of -d 0: $(wc -l < d25k.bed) rows"
$N python3 -I - $S $W > $W/tables/syng-gap.tsv <<'PY'
import sys
from collections import Counter, defaultdict
S, W = sys.argv[1:]; sys.path.insert(0, f"{S}/scripts")
from svp import overlap_bp, union
rd = lambda p: (l.rstrip("\n").split("\t") for l in open(p)); size = lambda v: sum(e - s for s, e in v)
length = {f[0]: int(f[7]) for f in rd(f"{S}/regions/regions.tsv") if f[0] != "name"}
def load(p):
    d = defaultdict(list)
    for f in rd(f"{W}/{p}.bed"): d[f[3], f[0]].append((int(f[1]), int(f[2])))
    return d
KEYS = ("regions", "rows", "bases", "bases_smaller_d", "lost", "pairs", "pairs_lost", "pairs_lost_all", "rows_between")   # pairs of region and sequence that the smaller distance returns, with a lost base, with every base lost. rows_between: from the end of one interval of the smaller distance to the start of a later one
print("run\tcompared_with\tregion_length", *KEYS, sep="\t")
for run, small, a, b in (("SYNG, -d 10k", "-d 0", "runs/syng.g30000.d10k/q", "gap/d0"), ("SYNG, -d 25k", "-d 0", "runs/syng.g30000.d25k/q", "gap/d0"), ("SYNG, -d 25k with the chain gap of -d 0", "-d 0", "gap/d25k", "gap/d0"),
                         ("FastGA, -d 25k", "-d 10k", "runs/paf.d25k/q", "runs/paf.d10k/q"), ("FastGA without filter, -d 25k", "-d 10k", "runs/paf.raw.d25k/q", "runs/paf.raw.d10k/q")):
    A, B, n = load(a), load(b), defaultdict(Counter); name = lambda x: ("all", "29 kb or more" if length[x] >= 29000 else "less than 29 kb")
    for x in length:
        for y in name(x): n[y]["regions"] += 1
    for k in A.keys() | B.keys():
        u, v = union(A.get(k, [])), union(B.get(k, [])); o = overlap_bp(u, v); z = B.get(k, [])
        c = Counter(rows=len(A.get(k, [])), bases=size(u), bases_smaller_d=size(v), lost=size(v) - o, pairs=bool(v), pairs_lost=size(v) > o, pairs_lost_all=bool(v) and o == 0, rows_between=sum(any(e == s2 for _, e in z) and any(s == e2 for s, _ in z) for s2, e2 in A.get(k, [])))
        for y in name(k[0]): n[y] += c
    for y, c in sorted(n.items()): print(run, small, y, *(int(c[h]) for h in KEYS), sep="\t")
PY
log "done"; cat $W/tables/syng-gap.tsv
