#!/usr/bin/env python3
"""Where the homologs of the Ty2 element in the caption of Fig. 5a lie: the other strains with at least half of the element in aligned columns, on a sequence of the same chromosome or only on other ones.
Usage: ty2.py ty2.bed NAME < PAF   (one line, without a header)"""
import sys, re, collections
T, s, e = open(sys.argv[1]).readline().split("\t")[:3]; s, e = int(s), int(e); strain, _, chrom = T.split("#")
own, other = collections.defaultdict(set), collections.defaultdict(set)
for l in sys.stdin:
    f = l.rstrip("\n").split("\t")
    for i, j in ((0, 5), (5, 0)):   # the element in the query, then in the target
        if f[i] != T or int(f[i + 3]) <= s or int(f[i + 2]) >= e or f[j].startswith(strain + "#"): continue
        back = i == 0 and f[4] == "-"; p = int(f[i + 3 if back else i + 2]); h, _, c = f[j].split("#")
        for n, op in re.findall(r"(\d+)([=XID])", next(x for x in f[12:] if x.startswith("cg:Z:"))):
            n = int(n)
            if op == ("D" if i == 0 else "I"): continue
            a, p = p, p - n if back else p + n
            if op in "=X": (own if chrom in c.split("_") else other)[h].update(range(max(min(a, p), s), min(max(a, p), e)))
half = lambda x: len(x) * 2 >= e - s
near = sorted(h for h in own if half(own[h])); far = sorted(h for h in other if half(other[h]) and h not in near)
print(sys.argv[2], len(near) + len(far), len(near), len(far), " ".join(near) or "none", sep="\t")
