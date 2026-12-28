"""Which end of the read does read_start mean when the path runs against the candidate? Reads that begin at base 0 or stop at the last base of a candidate must be clipped on the outer side."""
import gzip, sys, collections
r, t, inp, g = sys.argv[1:5]; F = '/moosefs/guarracino/impg-paper'
ln = {}; W = {}
for l in open(g):
    x = l.rstrip('\n').split('\t')
    if x[0] == 'S': ln[x[1]] = len(x[2])
    if x[0] == 'P': W[x[1]] = [(s[:-1], s[-1]) for s in x[2].split(',')]
first = {}; last = {}
for n, w in W.items(): first.setdefault(w[0], n); last.setdefault(w[-1], n)
flip = {'+': '-', '-': '+'}; C = collections.Counter()
import re
with gzip.open(f'{F}/genotype-above-2x/feat/reads/{inp}/{t}/{r}.tsv.gz', 'rt') as f:
    next(f)
    for l in f:
        x = l.rstrip('\n').split('\t'); L, qs, qe, ps, pe = int(x[3]), int(x[4]), int(x[5]), int(x[7]), int(x[8])
        if qs == 0 and qe == L: continue
        p = [(a[1:], '+' if a[0] == '>' else '-') for a in re.findall(r'[<>]\d+', x[6])]; tot = sum(ln[a] for a, _ in p)
        rv = [(a, flip[s]) for a, s in reversed(p)]
        # left end of a candidate
        if ps == 0 and p[0] in first: C['with the candidate, at its first base', 'start' * (qs > 0) + 'end' * (qe < L)] += 1
        if pe == tot and rv[0] in first: C['against the candidate, at its first base', 'start' * (qs > 0) + 'end' * (qe < L)] += 1
        if pe == tot and p[-1] in last: C['with the candidate, at its last base', 'start' * (qs > 0) + 'end' * (qe < L)] += 1
        if ps == 0 and rv[-1] in last: C['against the candidate, at its last base', 'start' * (qs > 0) + 'end' * (qe < L)] += 1
for k, v in sorted(C.items()): print(r, *k, v, sep='\t')
