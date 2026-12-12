#!/usr/bin/env python3
"""False call bp (donor calls outside every strict marker run) of two kept-call files of 17-opt-grid.py --dump, split into interior and
within 30 kb of a contig end, and the bp each one calls that the other does not, with the 10 largest stretches of each.
Usage: 04-untangle-diff.py RUNS_TSV FAI KEPT_A NAME_A KEPT_B NAME_B"""
import sys, time
from collections import defaultdict
runs_tsv, fai, ka, na, kb, nb = sys.argv[1:]
log = lambda m: print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
runs = defaultdict(list)
for i, l in enumerate(open(runs_tsv)):
    f = l.rstrip("\n").split("\t")
    if i == 0: h = {k: j for j, k in enumerate(f)}; continue
    runs[f[h["hap_contig"]]].append((int(f[h["hap_start"]]), int(f[h["hap_end"]])))
def calls(p):  # set of (contig, 100 bp window start, donor) as bp positions per contig
    out = defaultdict(set)
    for l in open(p):
        c, s, e, d = l.rstrip("\n").split("\t")[:4]
        out[c].update(range(int(s), int(e)))
    return out
A, B = calls(ka), calls(kb)
log("%s: %d calls bp, %s: %d" % (na, sum(map(len, A.values())), nb, sum(map(len, B.values()))))
def false(c, pos):
    rr = runs.get(c, [])
    return {p for p in pos if not any(s <= p < e for s, e in rr)}
def where(c, p): return "end" if p < 30000 or p >= L[c] - 30000 else "interior"
def stretches(c, pos):
    pos = sorted(pos); out = []
    for p in pos:
        if out and p == out[-1][1]: out[-1][1] = p + 1
        else: out.append([p, p + 1])
    return [(c, s, e) for s, e in out]
tot = defaultdict(int); only = {na: [], nb: []}
for c in set(A) | set(B):
    fa, fb = false(c, A.get(c, set())), false(c, B.get(c, set()))
    for n, f, g in ((na, fa, fb), (nb, fb, fa)):
        for p in f: tot[(n, where(c, p))] += 1
        for p in f - g: tot[(n + "_only", where(c, p))] += 1
        only[n] += stretches(c, f - g)
print("set\tinterior_bp\tend30kb_bp")
for n in (na, nb, na + "_only", nb + "_only"): print("%s\t%d\t%d" % (n, tot[(n, "interior")], tot[(n, "end")]))
for n in (na, nb):
    print("# largest false stretches called by %s only" % n)
    for c, s, e in sorted(only[n], key=lambda x: x[1] - x[2])[:10]: print("%s\t%s\t%d\t%d\t%d\t%s" % (n, c, s, e, e - s, where(c, s)))
log("end")
