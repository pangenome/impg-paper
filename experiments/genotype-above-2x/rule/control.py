#!/usr/bin/env python3
"""Controls that a gain is not a bug. Usage: control.py CALLS.tsv [PART]
1. the calls of a person against the true sequences of the next person of the list: a rule that finds the person in the reads loses them  2. calls with a candidate of the person / of others"""
import csv, sys
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
f, part = sys.argv[1], (sys.argv[2:] or ['all'])[0]; D = {(x['sample'], x['region']): (x['name_1'], x['name_2']) for x in csv.DictReader(open(f), delimiter='\t')}; t = next(csv.DictReader(open(f), delimiter='\t'))['test']; P = h.part(t); T = h.truth(t); K = [k for k in T if part in (P[k[1]], 'all') and k in D]
S = sorted({k[0] for k in K}); nxt = {s: S[(i + 1) % len(S)] for i, s in enumerate(S)}; hi = lambda q: sum(sum(x > 33 for x in v) for v in q.values() if v and v != 'own')
own = sum(sum(n.split('#')[0] == k[0] for n in D[k]) for k in K); K2 = [k for k in K if (nxt[k[0]], k[1]) in T]
print(t, part, f"calls {len(K)}, haplotypes {2 * len(K)}, own person {hi(h.score(t, {k: D[k] for k in K}))}, truth of the next person {hi(h.score(t, {(nxt[k[0]], k[1]): D[k] for k in K2}))} of {2 * len(K2)}, called names that are of the person {own}", sep='\t')
