#!/usr/bin/env python3
"""Tables of experiments/graph-cost from $GC/REGION/METHOD: totals (time.tsv), stages (impg: query.log markers mapped
onto the 1 s samples of rss.tsv; PGGB: the GNU time line pggb logs after each command), graph size and the path check
(each path spelled from its nodes equals its input sequence in combined.fa.gz). Prints markdown, writes $GC/*.tsv.
Usage: 04-tables.py (lambda01)"""
import gzip, hashlib, re, os
from datetime import datetime, timezone
GC = '/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/graph-cost'
REGIONS = 'chr16_70701860_71230722 chr2_950849_1367613 chr17_1003102_1229887 chr5_69415065_69446808 chr1_161649046_161681047 chr22_42617768_42649919'.split()
METHODS = ['pggb', 'impg-wfmash', 'impg-fastga']
MARKS = [('align', r'\] [0-9.]+s \d+ sequences, \d+ haplotypes'), ('filter', r'\[graph::align\]'), ('seqwish', r'\[graph::induce\]'),
         ('sort', r'\[sort\]'), ('smooth pass 1', r'\[smooth\] Pass 1/'), ('smooth pass 2', r'\[smooth\] Pass 2/'),
         ('gfaffix+unchop+sort', r'running gfaffix'), ('end', r'Query complete')]
RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def samples(d):
    return [(float(a), int(b), int(c), n, float(e)) for a, b, c, n, e in (l.rstrip('\n').split('\t') for l in list(open(f'{d}/rss.tsv'))[1:])]
def impg_stages(d):
    s = samples(d); t0 = s[0][0]; bounds = [('query', t0)]; i = 0
    for l in open(f'{d}/query.log'):
        m = re.match(r'\[(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ)', l)
        if m and i < len(MARKS) and re.search(MARKS[i][1], l):
            bounds.append((MARKS[i][0], datetime.strptime(m.group(1), '%Y-%m-%dT%H:%M:%SZ').replace(tzinfo=timezone.utc).timestamp())); i += 1
    assert i == len(MARKS), f'{d}: log markers found {i} of {len(MARKS)}, missing {MARKS[i][0]}'
    bounds[-1] = ('end', s[-1][0] + 1)
    cpu = lambda t: min(s, key=lambda x: abs(x[0] - t))[4]
    out = []
    for (n, a), (_, b) in zip(bounds, bounds[1:]):
        w = [x for x in s if a - 1 <= x[0] <= b]
        p = max(w, key=lambda x: x[1]) if w else (0, 0, 0, '-', 0)
        out.append((n, b - a, cpu(b) - cpu(a), p[1] / 2**20, p[3]))
    return out
def pggb_stages(d):
    lines = open(f'{d}/pggb.log').read().splitlines(); out = []
    for c, t in zip(lines, lines[1:]):
        m = re.match(r'([0-9.]+)s user ([0-9.]+)s system \S+ cpu ([0-9.]+)s total (\d+)Kb max memory', t)
        if m:
            u, sy, w, k = map(float, m.groups()); tool = ' '.join(c.split()[:2]) if c.startswith('odgi') else c.split()[0]
            if tool == 'wfmash': tool = 'wfmash align' if ' -i ' in c else 'wfmash map'
            out.append((tool, w, u + sy, k / 2**20, tool))
    tot = [float(x) for x in open(f'{d}/time.tsv').read().split()[-4:]]
    out.append(('COSIGT odgi paths + odgi sort, container', tot[0] - sum(x[1] for x in out), tot[1] + tot[2] - sum(x[2] for x in out), float('nan'), '-'))
    return out
def fasta(p):
    seqs, name = {}, None
    for l in gzip.open(p, 'rt'):
        if l[0] == '>': name = l[1:].split()[0]; seqs[name] = []
        else: seqs[name].append(l.strip())
    return {k: ''.join(v).upper() for k, v in seqs.items()}
def gfa_check(g, inp):
    seg, paths, edges = {}, {}, 0
    for l in open(g):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': seg[f[1]] = f[2]
        elif f[0] == 'L': edges += 1
        elif f[0] == 'P': paths[f[1]] = f[2]
    ok = rc = bad = 0
    for n, p in paths.items():
        sp = ''.join(seg[x[:-1]] if x[-1] == '+' else seg[x[:-1]][::-1].translate(RC) for x in p.split(',')).upper()
        q = inp.get(n)
        if q is None: bad += 1
        elif hashlib.md5(sp.encode()).digest() == hashlib.md5(q.encode()).digest(): ok += 1
        elif sp == q[::-1].translate(RC): rc += 1
        else: bad += 1
    return len(seg), edges, sum(map(len, seg.values())), len(paths), ok, rc, bad, len(set(inp) - set(paths))
tot, stg, gr = [], [], []
for r in REGIONS:
    inp = fasta(f'{GC}/{r}/input/combined.fa.gz')
    for m in METHODS:
        d = f'{GC}/{r}/{m}'
        if not os.path.exists(f'{d}/done'): print(f'missing {d}'); continue
        w, u, sy, k = (float(x) for x in open(f'{d}/time.tsv').read().split()[-4:])
        pk = max(samples(d), key=lambda x: x[1])
        tot.append((r, m, w, u + sy, k / 2**20, pk[1] / 2**20, pk[3]))
        stg += [(r, m) + x for x in (pggb_stages(d) if m == 'pggb' else impg_stages(d))]
        gr.append((r, m, len(inp), sum(map(len, inp.values()))) + gfa_check(f'{d}/g.gfa', inp))
def table(name, head, rows, fmt):
    with open(f'{GC}/{name}.tsv', 'w') as o:
        o.write('\t'.join(head) + '\n'); [o.write('\t'.join(map(str, x)) + '\n') for x in rows]
    print(f'\n{name}\n| ' + ' | '.join(head) + ' |\n|' + '---|' * len(head))
    for x in rows: print('| ' + ' | '.join(f.format(v) for f, v in zip(fmt, x)) + ' |')
table('totals', ['region', 'method', 'wall s', 'CPU s', 'peak RSS GB (largest process)', 'peak RSS GB (process tree)', 'largest process at tree peak'], tot, ['{}', '{}', '{:.1f}', '{:.1f}', '{:.2f}', '{:.2f}', '{}'])
table('stages', ['region', 'method', 'stage', 'wall s', 'CPU s', 'peak RSS GB', 'largest process at peak'], stg, ['{}', '{}', '{}', '{:.1f}', '{:.1f}', '{:.2f}', '{}'])
table('graphs', ['region', 'method', 'input sequences', 'input bp', 'nodes', 'edges', 'node bp', 'paths', 'paths = input', 'paths = reverse complement of input', 'paths differ or unknown name', 'inputs without path'], gr, ['{}'] * 12)
