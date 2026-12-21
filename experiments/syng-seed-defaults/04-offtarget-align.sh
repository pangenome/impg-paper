#!/usr/bin/env bash
# Which off-target sequence of the superset setting ab (human) is real homology: every piece of its q.bed outside the PAF intervals of the
# same region and haplotype is aligned to its own GRCh38 region (minimap2 2.26 -x asm20 -c --eqx, primary hits, one minimap2 per region),
# independent of impg. 05-human-split.py reads the hits. UCSC hg38 rmsk gives the interspersed and simple repeats of the regions.
# Usage: 04-offtarget-align.sh QBED   (writes $W/human/off/{pieces.tsv,hits.paf,rmsk.regions.bed,done})
set -euxo pipefail
source "$(dirname "$0")/config.sh"
export MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2 GH O=$W/human/off CORES
mkdir -p $O/r; cd $O; rm -f done
[ -s rmsk.txt.gz ] || curl -fsS -o rmsk.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
python3 -I - $CH/regions/regions.tsv $CH/runs/paf/q.bed $1 <<'P'
import sys, gzip, collections, bisect
D = collections.defaultdict
regs = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])][1:]
by = D(list)
for n, c, a, b, *_ in regs: by[c].append((int(a), int(b)))
rm = D(set)
for l in gzip.open("rmsk.txt.gz", "rt"):
    f = l.split("\t")
    if f[5] in by:
        a, b = int(f[6]), int(f[7])
        if any(a < y and b > x for x, y in by[f[5]]): rm[f[5]].add((a, b, f[11]))
with open("rmsk.regions.bed", "w") as o:
    for c in sorted(rm):
        for a, b, k in sorted(rm[c]): o.write(f"{c}\t{a}\t{b}\t{k}\n")
def read(p):
    d = D(list)
    for l in open(p):
        c, a, b, n = l.split("\t")[:4]
        if not c.startswith("grch38#1#"): d[(n, c)].append((int(a), int(b)))
    return d
def union(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
T, Q = read(sys.argv[2]), read(sys.argv[3])
n = bp = 0
with open("pieces.tsv", "w") as o:
    for (r, c), v in Q.items():
        t = union(T.get((r, c), []))
        for a, b in union(v):
            for x, y in t + [[10**12, 10**12]]:
                if y <= a: continue
                if min(x, b) - a >= 63: o.write(f"{r}\t{c}\t{a}\t{min(x, b)}\n"); n += 1; bp += min(x, b) - a
                a = max(a, y)
                if a >= b: break
print(f"pieces of 63 bp or more outside the PAF intervals: {n}, {bp} bp", file=sys.stderr)
P
one() {   # REGION: its pieces against its GRCh38 sequence
  set -euo pipefail
  r=$1; C=${r%%_*}; IFS=_ read -r _ a b _ <<< "$r"
  samtools faidx $GH/graph-ref/$C.grch38.fa.gz "grch38#1#$C:$((a + 1))-$b" > r/$r.ref.fa
  awk -F'\t' -v r=$r '$1 == r {print $2 ":" $3 + 1 "-" $4}' pieces.tsv > r/$r.list
  [ -s r/$r.list ] || { : > r/$r.paf; return; }
  samtools faidx -r r/$r.list $GH/partitions/$C.fa.gz > r/$r.fa
  taskset -c $CORES $MM2 -x asm20 -c --eqx --secondary=no -t 2 r/$r.ref.fa r/$r.fa 2> r/$r.err | awk -v r=$r -v OFS='\t' '{print r, $0}' > r/$r.paf
  rm r/$r.fa
}
export -f one
cut -f1 $CH/regions/regions.tsv | tail -n +2 | xargs -P 24 -I{} bash -c 'one {}'
cat r/*.paf > hits.paf
log "hits: $(wc -l < hits.paf) in $(ls r/*.paf | wc -l) regions"
echo 0 > done
