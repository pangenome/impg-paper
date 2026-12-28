#!/usr/bin/env python3
"""One table of all attempts of the idea depth from the tables of the single runs: right haplotypes (QV over 33) on the tune regions, on the hold regions only for the fixed rules.
Usage: attempts.py TABLES_FOLDER > attempts.tsv"""
import os, sys, re
T = sys.argv[1]; INP = {'impgd': 'FastGA graph', 'impgw': 'wfmash graph', 'syng': 'SYNG', 'syngk': 'SYNG, only used syncmers'}; PRES = {'impgd': 'fastga', 'impgw': 'wfmash', 'syng': 'syng', 'syngk': 'syng'}
FAM = [   # table, what we changed, decision for the other rows of this table, the row that went into a fixed rule and why
 ('pp', 'each read a point: ln(copies in the pair + eps) - g x expected reads', 'dropped: both mates together are better', None, ''),
 ('pp2', 'pp, expected reads only at starts on GRCh38 nodes, GC correction', 'dropped: no gain', None, ''),
 ('pp3', 'the two mates together one point (mates) or each read (reads)', 'dropped', 'mates eps0.01 g0.75', 'kept as the basis of points'),
 ('node', 'each node an observation (NB or Poisson), alone or cosine + b x ln L', 'dropped: edges help', None, ''),
 ('node2', 'node, with edges and masked features at a smaller weight', 'dropped: node3 is better', None, ''),
 ('node3', 'node2, around its best values', 'dropped', 'NB 0.2 outlier 0.01 edges x2 masked x0.1 expected tau 4', 'kept: rule nodes'),
 ('post', 'pp3, call = most expected right haplotypes (tau = trust in ln L)', 'dropped', 'eps0.01 g0.75 expected, tau 1', 'kept'),
 ('loo', 'pp3 (highest) and post (expected) without the two sequences of the person', 'dropped', 'eps0.01 g0.75 expected', 'kept'),
 ('nbin', 'pp3, reads of a window of W bases share a random depth (NB, phi)', 'dropped: no gain', None, ''),
 ('mix', 'post, weight by edits, starts on GRCh38 nodes, limit on copies', 'dropped: no gain or a loss', None, ''),
 ('eps', 'post, outlier part that grows with the edits', 'dropped', 'by edits x1', 'kept, size set by refit2'),
 ('single', 'dec, weight w or outlier part k for reads without a mate', 'dropped', 'single w0', 'kept: left out'),
 ('dec', 'eps, scan of outlier part x, expected reads g, tau, delta', 'dropped', 'x1 g0.75 tau1 delta0.03', 'kept'),
 ('refit', 'leff2, outlier part as measured by fit.py', 'dropped', None, ''),
 ('refit2', 'refit, larger outlier parts', 'dropped', 'one mate 0.01(1+1E) none 0.003(1+1.5E)', 'kept: rule points'),
 ('rob', 'dec, a window of W bases counts at most C against a pair', 'dropped: no gain', None, ''),
 ('comb', 'dec + c x cosine of impg', 'dropped', 'c30 expected', 'kept for SYNG'),
 ('leff', 'dec, fewer expected reads on stretches without GRCh38 nodes', 'dropped: loses haplotypes', None, ''),
 ('leff2', 'dec, share of expected reads at starts without a GRCh38 31-mer', 'dropped', 'g0.75 share 0.1', 'kept'),
 ('leff3', 'leff2, weight of the fragments that lie there', 'dropped: no gain', None, ''),
 ('pdepth', 'leff2, depth from the region, the person, or between', 'dropped: the region is enough', 'g0.75 region', 'kept'),
 ('synggrid', 'SYNG reads: outlier part x, expected reads g, + c x cosine', 'dropped', 'x0.3 bases g0.5 cosine x30', 'kept: rule points for SYNG'),
 ('syngpairs', 'synggrid without the reads that have no mate', 'dropped: loses haplotypes', None, ''),
 ('nearv', 'leff2, one more edit than the best place costs less', 'dropped: no gain', None, '')]
ONLY = {'comb': ('syng', 'syngk'), 'node3': ('impgd', 'impgw'), 'dec': ('impgd', 'impgw'), 'pp3': ('impgd', 'impgw')}   # inputs for which the row went into a fixed rule
def rows(f):
    base = None
    for l in open(f):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'rule': base = m[1].strip() if (m := re.search(r'against (.*?)(?: at.*)?$', c[-1])) else 'present impg'; base = 'present impg' if base == 'impg' else base; continue
        if base is None or len(c) < 9 or not c[1].isdigit(): base = None if not l.strip() else base; continue
        n = list(map(int, c[1:5])); yield c[0], n, c[-4:], base
print('part of the study', 'reads and graph', 'candidates', 'rule', 'what we changed', *(f'tune {x}' for x in ('1X', '2X', '5X', '30X', 'sum')), *(f'hold {x}' for x in ('1X', '2X', '5X', '30X', 'sum')), *(f'repaired/spoiled/changed {x}' for x in ('1X', '2X', '5X', '30X')), 'repaired and spoiled against', 'decision', 'table', sep='\t')
st = {}
for l in open(f'{T}/stored.tsv'):
    c = l.rstrip('\n').split('\t'); st.setdefault(c[0], {})[c[1]] = c[2:6]
for p, v in st.items():
    if p != 'program': print('programs', '', 'all', {'fastga': 'present impg + FastGA', 'wfmash': 'present impg + wfmash', 'syng': 'present impg + SYNG', 'cosigt': 'COSIGT', 'locityper': 'Locityper 1.8.2'}.get(p, 'Locityper 1.8.2, ' + p[10:]), 'stored calls', *v['tune'], sum(map(int, v['tune'])), *v['hold'], sum(map(int, v['hold'])), *'----', '', '', 'stored.tsv', sep='\t')
def final(part):   # rows of count.py
    o = {}
    f = f'{T}/final.{part}.tsv'
    if os.path.exists(f):
        for l in open(f):
            c = l.rstrip('\n').split('\t')
            if c[0] == part: o[c[1]] = c[2:]
    return o
tu, ho = final('tune'), final('hold')
for r in tu: h = ho.get(r); print('fixed rules', INP[r.split()[1]], 'all', r.split()[0], 'calls of depth.py, counted with harness.py', *tu[r][:4], sum(map(int, tu[r][:4])), *((*h[:4], sum(map(int, h[:4]))) if h else '-----'), *tu[r][4:8], 'present impg, tune', 'kept', 'final.tune.tsv, final.hold.tsv', sep='\t')
for r in ho: print('fixed rules', INP[r.split()[1]], 'all', r.split()[0], 'repaired and spoiled on hold', *'-----', *ho[r][:4], sum(map(int, ho[r][:4])), *ho[r][4:8], 'present impg, hold', 'kept', 'final.hold.tsv', sep='\t')
n = 0
for fam, what, dec, keep, why in FAM:
    for f in sorted(os.listdir(T)):
        m = re.fullmatch(rf'{fam}(\.loo)?(?:\.(impgd|impgw|syng|syngk))?(\.loo)?\.tsv', f)
        if not m: continue
        for r, c, d, base in rows(f'{T}/{f}'): n += 1; print(fam, INP[m[2] or 'syngk'], 'without the person' if m[1] or m[3] or fam == 'loo' else 'all', r, what, *c, sum(c), *'-----', *d, base, 'present impg' if r == 'impg' else why if r == keep and (fam not in ONLY or m[2] in ONLY[fam]) else dec, f, sep='\t')
print(n, 'rows of attempts', file=sys.stderr)
